// mex_polmc.cpp
//
// MATLAB MEX gateway for the polarized Monte Carlo engine.
//
//   [A, BRDF_S, BTDF_S, R_tot, T_tot] = polmc_engine(in)
//
// transports in.N photons for ONE incident Stokes state. The MATLAB driver
// computes the Mie phase matrix and loops the four input states (H,V,P,R),
// so this gateway handles a single state per call (mirroring the MATLAB
// transportOneState.m so the post-processing is reused).
//
// Inputs (fields of the struct `in`):
//   scalars: mus, mua, albedo, slab, nz, n_theta, n_phi, n_medium, n_outside,
//            N, roulette_threshold, roulette_chance, seed   (index_offset optional)
//   arrays : s11, s12, s33, s43  (1 x (nangles+1)),  S_in (1x4),  U_in (1x3)
//
// Outputs:
//   A      : nz x 1                (absorbed weight per depth bin, summed)
//   BRDF_S : n_theta x n_phi x 4   (reflected   sum W*S)
//   BTDF_S : n_theta x n_phi x 4   (transmitted sum W*S)
//   R_tot  : 1 x 4                 (total reflected   sum W*S)
//   T_tot  : 1 x 4                 (total transmitted sum W*S)

#include "mex.h"
#include "engine.hpp"

#include <cstring>

static double getScalar(const mxArray *s, const char *name) {
    const mxArray *f = mxGetField(s, 0, name);
    if (!f) mexErrMsgIdAndTxt("polmc:field", "Missing input field: %s", name);
    return mxGetScalar(f);
}

static const double *getArray(const mxArray *s, const char *name, mwSize &n) {
    const mxArray *f = mxGetField(s, 0, name);
    if (!f) mexErrMsgIdAndTxt("polmc:field", "Missing input field: %s", name);
    n = mxGetNumberOfElements(f);
    return mxGetPr(f);
}

void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    if (nrhs != 1 || !mxIsStruct(prhs[0])) {
        mexErrMsgIdAndTxt("polmc:usage",
            "Usage: [A,BRDF_S,BTDF_S,R_tot,T_tot] = polmc_engine(in)   (in must be a struct)");
    }
    const mxArray *in = prhs[0];

    // ---- scalar parameters ----
    Params p;
    p.mus       = getScalar(in, "mus");
    p.mua       = getScalar(in, "mua");
    p.albedo    = getScalar(in, "albedo");
    p.slab      = getScalar(in, "slab");
    p.n_medium  = getScalar(in, "n_medium");
    p.n_outside = getScalar(in, "n_outside");
    p.theta_in  = getScalar(in, "theta_in");
    p.phi_in    = getScalar(in, "phi_in");
    p.N         = (long long)getScalar(in, "N");
    p.nz        = (int)getScalar(in, "nz");
    p.n_theta   = (int)getScalar(in, "n_theta");
    p.n_phi     = (int)getScalar(in, "n_phi");
    p.roulette_threshold = getScalar(in, "roulette_threshold");
    p.roulette_chance    = getScalar(in, "roulette_chance");
    p.seed      = (uint64_t)getScalar(in, "seed");

    const mxArray *fo = mxGetField(in, 0, "index_offset");
    p.index_offset = fo ? (long long)mxGetScalar(fo) : 0;

    // ---- phase-matrix tables ----
    Phase ph;
    mwSize n11, n12, n33, n43;
    const double *s11 = getArray(in, "s11", n11);
    const double *s12 = getArray(in, "s12", n12);
    const double *s33 = getArray(in, "s33", n33);
    const double *s43 = getArray(in, "s43", n43);
    ph.nangles = (int)n11 - 1;
    ph.s11.assign(s11, s11 + n11);
    ph.s12.assign(s12, s12 + n12);
    ph.s33.assign(s33, s33 + n33);
    ph.s43.assign(s43, s43 + n43);

    // ---- incident Stokes + direction ----
    mwSize nS, nU;
    const double *Sp = getArray(in, "S_in", nS);
    const double *Up = getArray(in, "U_in", nU);
    if (nS < 4 || nU < 3) mexErrMsgIdAndTxt("polmc:size", "S_in must have 4 and U_in 3 elements");
    double S_in[4] = {Sp[0], Sp[1], Sp[2], Sp[3]};
    double U_in[3] = {Up[0], Up[1], Up[2]};

    // ---- run ----
    Accum out;
    transportOneState(p, S_in, U_in, ph, out);

    // ---- outputs ----
    plhs[0] = mxCreateDoubleMatrix((mwSize)p.nz, 1, mxREAL);
    std::memcpy(mxGetPr(plhs[0]), out.A.data(), sizeof(double) * p.nz);

    mwSize dims[3] = {(mwSize)p.n_theta, (mwSize)p.n_phi, 4};
    plhs[1] = mxCreateNumericArray(3, dims, mxDOUBLE_CLASS, mxREAL);
    std::memcpy(mxGetPr(plhs[1]), out.BRDF_S.data(), sizeof(double) * out.BRDF_S.size());
    plhs[2] = mxCreateNumericArray(3, dims, mxDOUBLE_CLASS, mxREAL);
    std::memcpy(mxGetPr(plhs[2]), out.BTDF_S.data(), sizeof(double) * out.BTDF_S.size());

    plhs[3] = mxCreateDoubleMatrix(1, 4, mxREAL);
    std::memcpy(mxGetPr(plhs[3]), out.R_tot, sizeof(double) * 4);
    plhs[4] = mxCreateDoubleMatrix(1, 4, mxREAL);
    std::memcpy(mxGetPr(plhs[4]), out.T_tot, sizeof(double) * 4);
}
