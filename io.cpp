// io.cpp  -- binary I/O for the standalone path (see io.hpp).

#include "io.hpp"
#include <cstdio>
#include <cstdlib>

static void die(const char *msg) {
    std::fprintf(stderr, "polmc I/O error: %s\n", msg);
    std::exit(1);
}

static double rd(std::FILE *f) {
    double x;
    if (std::fread(&x, sizeof(double), 1, f) != 1) die("unexpected end of input file");
    return x;
}

EngineInput readEngineInput(const std::string &path) {
    std::FILE *f = std::fopen(path.c_str(), "rb");
    if (!f) die("cannot open input file");

    // Header (18 doubles) -- order must match writeEngineInput.m
    double magic   = rd(f);
    if (magic != 20240603.0) die("bad magic number in input file");
    int nstates    = (int)rd(f);
    int nangles    = (int)rd(f);

    EngineInput E;
    Params &p = E.p;
    p.mus       = rd(f);
    p.mua       = rd(f);
    p.albedo    = rd(f);
    p.slab      = rd(f);
    p.n_medium  = rd(f);
    p.n_outside = rd(f);
    p.theta_in  = rd(f);
    p.phi_in    = rd(f);
    p.N         = (long long)rd(f);
    p.nz        = (int)rd(f);
    p.n_theta   = (int)rd(f);
    p.n_phi     = (int)rd(f);
    p.roulette_threshold = rd(f);
    p.roulette_chance    = rd(f);
    p.seed      = (uint64_t)rd(f);

    // Phase tables (each nangles+1 long)
    int nA = nangles + 1;
    E.phase.nangles = nangles;
    E.phase.s11.resize(nA); for (int i = 0; i < nA; ++i) E.phase.s11[i] = rd(f);
    E.phase.s12.resize(nA); for (int i = 0; i < nA; ++i) E.phase.s12[i] = rd(f);
    E.phase.s33.resize(nA); for (int i = 0; i < nA; ++i) E.phase.s33[i] = rd(f);
    E.phase.s43.resize(nA); for (int i = 0; i < nA; ++i) E.phase.s43[i] = rd(f);

    // Incident direction
    for (int i = 0; i < 3; ++i) E.U_in[i] = rd(f);

    // Input states (nstates x 4, state-major)
    E.states.resize(nstates);
    for (int s = 0; s < nstates; ++s) {
        E.states[s].resize(4);
        for (int k = 0; k < 4; ++k) E.states[s][k] = rd(f);
    }

    std::fclose(f);
    return E;
}

void writeAccum(const std::string &path, const Params &p, const std::vector<Accum> &accums) {
    std::FILE *f = std::fopen(path.c_str(), "wb");
    if (!f) die("cannot open output file");

    int nstates = (int)accums.size();
    double header[4] = {(double)nstates, (double)p.nz, (double)p.n_theta, (double)p.n_phi};
    std::fwrite(header, sizeof(double), 4, f);

    for (int s = 0; s < nstates; ++s) {
        const Accum &a = accums[s];
        std::fwrite(a.A.data(),      sizeof(double), a.A.size(), f);
        std::fwrite(a.BRDF_S.data(), sizeof(double), a.BRDF_S.size(), f);
        std::fwrite(a.BTDF_S.data(), sizeof(double), a.BTDF_S.size(), f);
        std::fwrite(a.R_tot,         sizeof(double), 4, f);
        std::fwrite(a.T_tot,         sizeof(double), 4, f);
        double launched = (double)a.launched;
        std::fwrite(&launched,       sizeof(double), 1, f);
    }

    std::fclose(f);
}
