// engine.hpp
//
// Data types and the entry point for the polarized Monte Carlo transport
// engine. This is a faithful C++ port of the validated MATLAB engine in
// PolarizedMC/src (transportOneState.m and its helpers).
//
// The engine transports photons for ONE incident Stokes state through a
// semi-infinite scattering slab and records:
//   - the depth-resolved absorption profile A(z),
//   - the reflected/transmitted Stokes vectors binned by exit angle (theta,phi).
//
// The polarization state is kept normalized to I = 1; the photon energy is
// carried by a scalar weight W, so every deposit and exit is weighted by W.
// Knows nothing about MATLAB or files (those live in the wrappers).

#ifndef POLMC_ENGINE_HPP
#define POLMC_ENGINE_HPP

#include <vector>
#include <cstdint>

// Single-scattering Mueller-matrix elements, tabulated over (nangles+1) angles
// from theta = 0 to theta = pi (index 0 = forward). Same layout as the MATLAB
// buildPhaseMatrix output.
struct Phase {
    std::vector<double> s11, s12, s33, s43;  // each length nangles+1
    int nangles = 0;
};

// All scalar simulation parameters.
struct Params {
    double mus      = 0.0;   // scattering coefficient [cm^-1]
    double mua      = 0.0;   // absorption coefficient [cm^-1]
    double albedo   = 0.0;   // mus / (mus + mua)
    double slab     = 0.0;   // slab thickness [cm]
    double n_medium = 1.0;   // refractive index inside the slab
    double n_outside = 1.0;  // refractive index outside (air)
    double theta_in = 0.0;   // incidence polar angle [rad]
    double phi_in   = 0.0;   // incidence azimuth [rad]
    long long N     = 0;     // photons to launch for this state
    int nz          = 0;     // depth bins for A(z)
    int n_theta     = 0;     // exit polar bins  over [0, pi/2]
    int n_phi       = 0;     // exit azimuth bins over [0, 2*pi]
    double roulette_threshold = 0.01;
    double roulette_chance    = 0.1;
    uint64_t seed   = 1;     // base RNG seed
    long long index_offset = 0;  // added to the photon index when seeding the RNG.
                                 // 0 for the MEX; taskID*N for a job-array task, so that
                                 // merging K tasks of N photons equals one run of K*N
                                 // photons with the same seed (up to FP summation order).
};

// Accumulators (raw sums, not yet normalized).
struct Accum {
    std::vector<double> A;        // length nz
    std::vector<double> BRDF_S;   // n_theta * n_phi * 4, column-major (it, ip, k)
    std::vector<double> BTDF_S;   // n_theta * n_phi * 4
    double R_tot[4] = {0, 0, 0, 0};
    double T_tot[4] = {0, 0, 0, 0};
    long long launched = 0;

    void resize(const Params &p) {
        A.assign(p.nz, 0.0);
        BRDF_S.assign((size_t)p.n_theta * p.n_phi * 4, 0.0);
        BTDF_S.assign((size_t)p.n_theta * p.n_phi * 4, 0.0);
        for (int k = 0; k < 4; ++k) { R_tot[k] = 0.0; T_tot[k] = 0.0; }
        launched = 0;
    }
};

// Transport p.N photons for one incident Stokes state. Uses OpenMP internally
// (with per-photon seeding) and writes the summed accumulators into out.
void transportOneState(const Params &p,
                       const double S_in[4],
                       const double U_in[3],
                       const Phase &phase,
                       Accum &out);

#endif  // POLMC_ENGINE_HPP
