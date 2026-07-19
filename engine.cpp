// engine.cpp
//
// Polarized Monte Carlo transport engine for a semi-infinite scattering slab.
// Faithful C++ port of the validated MATLAB engine in PolarizedMC/src
// (transportOneState.m and its helpers). See engine.hpp for the data types.
//
// Conventions carried over from the validated MATLAB version:
//   - The Stokes vector is kept in the meridian frame during transport and
//     normalized to I = 1; energy is carried by the scalar weight W.
//   - Exits are recorded in the LAB frame via toLabFrame, whose rotation sign
//     is keyed on sign(U[2]) (+azimuth for reflectance/up, -azimuth for
//     transmittance/down). This is the debugged sign that makes transmitted
//     Q/U correct.
//   - Polarized Fresnel uses the wavevector-z-component + dielectric form with
//     COMPLEX amplitudes, so TIR falls out as a Fresnel-rhomb retarder.

#include "engine.hpp"
#include "rng.hpp"

#include <cmath>
#include <complex>

#ifdef _OPENMP
#include <omp.h>
#endif

static const double PI = 3.14159265358979323846;

// ---- rotateStokes (rotSphi): rotate a Stokes vector by 2*phi -------------
static inline void rotateStokes(const double S[4], double phi, double out[4]) {
    double c = std::cos(2.0 * phi);
    double s = std::sin(2.0 * phi);
    double q = S[1], u = S[2];
    out[0] = S[0];
    out[1] =  q * c + u * s;
    out[2] = -q * s + u * c;
    out[3] = S[3];
}

// ---- updateDirection (updateU): new direction cosines after scattering ---
static inline void updateDirection(const double U[3], double phi, double theta, double U2[3]) {
    double ux = U[0], uy = U[1], uz = U[2];

    double ct = std::cos(theta);
    double st = std::sqrt(1.0 - ct * ct);
    double cp = std::cos(phi);
    double sp = (phi < PI) ? std::sqrt(1.0 - cp * cp) : -std::sqrt(1.0 - cp * cp);

    if (1.0 - std::fabs(uz) <= 1e-12) {
        U2[0] = st * cp;
        U2[1] = st * sp;
        U2[2] = (uz >= 0) ? ct : -ct;
    } else {
        double temp = std::sqrt(1.0 - uz * uz);
        U2[0] = st * (ux * uz * cp - uy * sp) / temp + ux * ct;
        U2[1] = st * (uy * uz * cp + ux * sp) / temp + uy * ct;
        U2[2] = -st * cp * temp + uz * ct;
    }
}

// ---- sampleScatter: rejection sampling of (theta, phi) -------------------
static inline void sampleScatter(const double S[4], const Phase &ph, Rng &rng,
                                 double &theta, double &phi, int &ithedeg) {
    int nangles = ph.nangles;
    for (;;) {
        theta = std::acos(2.0 * rng.next() - 1.0);
        phi   = rng.next() * 2.0 * PI;

        double c2 = std::cos(2.0 * phi);
        double s2 = std::sin(2.0 * phi);

        double I0 = ph.s11[0] * S[0] + ph.s12[0] * (S[1] * c2 + S[2] * s2);

        int idx = (int)std::floor(theta * nangles / PI);   // 0-based (forward = 0)
        if (idx < 0) idx = 0;
        else if (idx > nangles) idx = nangles;
        ithedeg = idx;

        double I = ph.s11[idx] * S[0] + ph.s12[idx] * (S[1] * c2 + S[2] * s2);

        if (rng.next() * I0 < I) break;
    }
}

// ---- scatterStokes: meridian rotate -> Mueller -> back-rotate -> renorm --
static inline void scatterStokes(double S[4], const double U[3], const double U2[3],
                                 double phi, double theta, int ithedeg, const Phase &ph) {
    double s11 = ph.s11[ithedeg];
    double s12 = ph.s12[ithedeg];
    double s33 = ph.s33[ithedeg];
    double s43 = ph.s43[ithedeg];

    double Sr[4];
    rotateStokes(S, phi, Sr);

    double Sm[4];
    Sm[0] =  s11 * Sr[0] + s12 * Sr[1];
    Sm[1] =  s12 * Sr[0] + s11 * Sr[1];
    Sm[2] =  s33 * Sr[2] + s43 * Sr[3];
    Sm[3] = -s43 * Sr[2] + s33 * Sr[3];

    double ct = std::cos(theta);
    double temp = std::sqrt(1.0 - ct * ct) * std::sqrt(1.0 - U2[2] * U2[2]);

    double cosi;
    if (temp == 0.0) {
        cosi = 0.0;
    } else {
        if (phi > PI && phi < 2.0 * PI) {
            cosi =  (U2[2] * ct - U[2]) / temp;
        } else {
            cosi = -(U2[2] * ct - U[2]) / temp;
        }
        if (cosi > 1.0) cosi = 1.0;
        else if (cosi < -1.0) cosi = -1.0;
    }
    double sini = std::sqrt(1.0 - cosi * cosi);

    double cos22 = 2.0 * cosi * cosi - 1.0;
    double sin22 = 2.0 * sini * cosi;

    double Sf[4];
    Sf[0] = Sm[0];
    Sf[1] = Sm[1] * cos22 - Sm[2] * sin22;
    Sf[2] = Sm[1] * sin22 + Sm[2] * cos22;
    Sf[3] = Sm[3];

    S[0] = 1.0;
    S[1] = Sf[1] / Sf[0];
    S[2] = Sf[2] / Sf[0];
    S[3] = Sf[3] / Sf[0];
}

// ---- fresnelBoundary: polarized Fresnel at a flat z-interface ------------
// Returns 0 = reflect (S,U continue), 1 = transmit (S,U are the outgoing/
// external state). S is assumed to be in the meridian frame on entry.
static inline int fresnelBoundary(double S[4], double U[3], double n_i, double n_t, Rng &rng) {
    typedef std::complex<double> cd;

    double uz  = U[2];
    double w_i = n_i * std::fabs(uz);
    cd     w_t = std::sqrt(cd(n_t * n_t - n_i * n_i * (1.0 - uz * uz), 0.0));

    cd ni2(n_i * n_i, 0.0), nt2(n_t * n_t, 0.0);
    cd r_s = (w_i - w_t) / (w_i + w_t);
    cd r_p = (nt2 * w_i - ni2 * w_t) / (nt2 * w_i + ni2 * w_t);
    cd t_s = (2.0 * w_i) / (w_i + w_t);
    cd t_p = (2.0 * n_i * n_t * w_i) / (nt2 * w_i + ni2 * w_t);

    double Rs = std::norm(r_s);   // |r_s|^2
    double Rp = std::norm(r_p);
    double rew = std::real(w_t / cd(w_i, 0.0));
    double Ts = rew * std::norm(t_s);
    double Tp = rew * std::norm(t_p);

    double R = 0.5 * (Rs + Rp) + 0.5 * (Rs - Rp) * S[1];
    if (R > 1.0) R = 1.0;
    else if (R < 0.0) R = 0.0;

    if (rng.next() < R) {
        // ----- reflect -----
        double a = (Rs + Rp) / 2.0;
        double b = (Rs - Rp) / 2.0;
        double c = std::real(std::conj(r_s) * r_p);
        double d = std::imag(std::conj(r_s) * r_p);

        double Sn[4];
        Sn[0] =  a * S[0] + b * S[1];
        Sn[1] =  b * S[0] + a * S[1];
        Sn[2] =  c * S[2] + d * S[3];
        Sn[3] = -d * S[2] + c * S[3];
        for (int k = 0; k < 4; ++k) S[k] = Sn[k] / Sn[0];

        U[2] = -U[2];
        return 0;
    } else {
        // ----- transmit -----
        double A = (Ts + Tp) / 2.0;
        double B = (Ts - Tp) / 2.0;
        double C = std::real(std::conj(t_s) * t_p) * rew;

        double Sn[4];
        Sn[0] = A * S[0] + B * S[1];
        Sn[1] = B * S[0] + A * S[1];
        Sn[2] = C * S[2];
        Sn[3] = C * S[3];
        for (int k = 0; k < 4; ++k) S[k] = Sn[k] / Sn[0];

        double sgn = (uz >= 0) ? 1.0 : -1.0;
        U[0] = (n_i / n_t) * U[0];
        U[1] = (n_i / n_t) * U[1];
        U[2] = sgn * std::real(w_t) / n_t;
        double nrm = std::sqrt(U[0] * U[0] + U[1] * U[1] + U[2] * U[2]);
        U[0] /= nrm; U[1] /= nrm; U[2] /= nrm;
        return 1;
    }
}

// ---- binExit: map an exit direction to (theta,phi) bin indices -----------
// Sets it,ip to 0-based indices, or -1 if out of range.
static inline void binExit(const double U[3], bool top, int n_theta, int n_phi,
                           int &it, int &ip) {
    double ct = top ? -U[2] : U[2];
    if (ct > 1.0) ct = 1.0;
    else if (ct < -1.0) ct = -1.0;

    double theta = std::acos(ct);
    double phi = std::atan2(U[1], U[0]);
    if (phi < 0.0) phi += 2.0 * PI;

    double dtheta = (PI / 2.0) / n_theta;
    double dphi   = (2.0 * PI) / n_phi;

    it = (int)std::floor(theta / dtheta);
    ip = (int)std::floor(phi / dphi);

    if (it == n_theta) it = n_theta - 1;   // include the theta = pi/2 right edge
    if (ip == n_phi)   ip = n_phi - 1;      // include the phi = 2*pi right edge

    if (it < 0 || it >= n_theta) it = -1;
    if (ip < 0 || ip >= n_phi)   ip = -1;
}

// ---- toLabFrame: rotate an exiting Stokes vector to the lab frame --------
static inline void toLabFrame(const double S[4], const double U[3], double out[4]) {
    double psi = std::atan2(U[1], U[0]);
    double sgn = (U[2] > 0) - (U[2] < 0);   // sign(U[2]): +1, 0, -1
    rotateStokes(S, -sgn * psi, out);
}

// ---- accumulate W*S into a (theta,phi,k) bin (column-major) --------------
static inline void addBin(std::vector<double> &arr, int it, int ip,
                          int n_theta, int n_phi, double W, const double S[4]) {
    for (int k = 0; k < 4; ++k) {
        arr[(size_t)it + (size_t)ip * n_theta + (size_t)k * n_theta * n_phi] += W * S[k];
    }
}

// ---- transport a single photon, accumulating into acc --------------------
static void transportOnePhoton(const Params &p, const double S_in[4], const double U_in[3],
                               const Phase &phase, Rng &rng, Accum &acc) {
    double X[3] = {0.0, 0.0, 0.0};
    double U[3] = {U_in[0], U_in[1], U_in[2]};
    double S[4] = {S_in[0], S_in[1], S_in[2], S_in[3]};
    double W = 1.0;

    double dz = p.slab / p.nz;
    double mut = p.mus + p.mua;

    // Entry through the top surface (air -> medium)
    int ev = fresnelBoundary(S, U, p.n_outside, p.n_medium, rng);
    if (ev == 0) {
        // Specular reflection back into air -> reflectance
        double Sr[4]; toLabFrame(S, U, Sr);
        for (int k = 0; k < 4; ++k) acc.R_tot[k] += W * Sr[k];
        int it, ip; binExit(U, true, p.n_theta, p.n_phi, it, ip);
        if (it >= 0 && ip >= 0) addBin(acc.BRDF_S, it, ip, p.n_theta, p.n_phi, W, Sr);
        return;
    }

    bool alive = true;
    while (alive) {
        double step = -std::log(rng.next()) / mut;
        double Xn[3] = {X[0] + step * U[0], X[1] + step * U[1], X[2] + step * U[2]};

        if (Xn[2] < 0.0) {
            // crossed the top surface
            double t = (0.0 - X[2]) / U[2];
            double Xhit[3] = {X[0] + t * U[0], X[1] + t * U[1], 0.0};

            int e = fresnelBoundary(S, U, p.n_medium, p.n_outside, rng);
            if (e == 1) {
                double Sr[4]; toLabFrame(S, U, Sr);
                for (int k = 0; k < 4; ++k) acc.R_tot[k] += W * Sr[k];
                int it, ip; binExit(U, true, p.n_theta, p.n_phi, it, ip);
                if (it >= 0 && ip >= 0) addBin(acc.BRDF_S, it, ip, p.n_theta, p.n_phi, W, Sr);
                alive = false;
            } else {
                X[0] = Xhit[0]; X[1] = Xhit[1]; X[2] = Xhit[2];
            }

        } else if (Xn[2] > p.slab) {
            // crossed the bottom surface
            double t = (p.slab - X[2]) / U[2];
            double Xhit[3] = {X[0] + t * U[0], X[1] + t * U[1], p.slab};

            int e = fresnelBoundary(S, U, p.n_medium, p.n_outside, rng);
            if (e == 1) {
                double Sr[4]; toLabFrame(S, U, Sr);
                for (int k = 0; k < 4; ++k) acc.T_tot[k] += W * Sr[k];
                int it, ip; binExit(U, false, p.n_theta, p.n_phi, it, ip);
                if (it >= 0 && ip >= 0) addBin(acc.BTDF_S, it, ip, p.n_theta, p.n_phi, W, Sr);
                alive = false;
            } else {
                X[0] = Xhit[0]; X[1] = Xhit[1]; X[2] = Xhit[2];
            }

        } else {
            // interior interaction
            X[0] = Xn[0]; X[1] = Xn[1]; X[2] = Xn[2];

            int zbin = (int)std::floor(X[2] / dz);
            if (zbin < 0) zbin = 0;
            else if (zbin >= p.nz) zbin = p.nz - 1;

            double dW = W * (1.0 - p.albedo);
            acc.A[zbin] += dW;
            W -= dW;

            double theta, phi; int ithedeg;
            sampleScatter(S, phase, rng, theta, phi, ithedeg);
            double Un[3];
            updateDirection(U, phi, theta, Un);
            scatterStokes(S, U, Un, phi, theta, ithedeg, phase);
            U[0] = Un[0]; U[1] = Un[1]; U[2] = Un[2];

            if (W < p.roulette_threshold) {
                if (rng.next() <= p.roulette_chance) {
                    W /= p.roulette_chance;
                } else {
                    alive = false;
                }
            }
        }
    }
}

// ---- transportOneState: OpenMP loop over photons, with reduction ---------
void transportOneState(const Params &p, const double S_in[4], const double U_in[3],
                       const Phase &phase, Accum &out) {
    out.resize(p);

    #pragma omp parallel
    {
        Accum local;
        local.resize(p);

        #pragma omp for schedule(static)
        for (long long i = 0; i < p.N; ++i) {
            Rng rng(p.seed, (uint64_t)(p.index_offset + i));
            transportOnePhoton(p, S_in, U_in, phase, rng, local);
        }

        #pragma omp critical
        {
            for (int z = 0; z < p.nz; ++z) out.A[z] += local.A[z];
            for (size_t j = 0; j < out.BRDF_S.size(); ++j) {
                out.BRDF_S[j] += local.BRDF_S[j];
                out.BTDF_S[j] += local.BTDF_S[j];
            }
            for (int k = 0; k < 4; ++k) {
                out.R_tot[k] += local.R_tot[k];
                out.T_tot[k] += local.T_tot[k];
            }
        }
    }

    out.launched = p.N;
}
