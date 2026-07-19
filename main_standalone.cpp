// main_standalone.cpp
//
// Standalone (no MATLAB) driver for the job-array path on a supercomputer.
//
//   polmc <input.bin> <task_id> [out.bin]
//
// Reads the engine-input file written by writeEngineInput.m, runs all input
// states, and writes a per-task accumulator file. SLURM sets <task_id> to
// $SLURM_ARRAY_TASK_ID; the task uses photon-index block [task_id*N, (task_id+1)*N),
// so merging K tasks of N photons equals one run of K*N photons with the same
// seed (up to floating-point summation order). mergeJobResults.m sums the files.
//
// Build: see Makefile (g++ -O3 -fopenmp -std=c++17). Threads via OMP_NUM_THREADS.

#include "engine.hpp"
#include "io.hpp"

#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

int main(int argc, char **argv) {
    if (argc < 3) {
        std::fprintf(stderr, "usage: %s <input.bin> <task_id> [out.bin]\n", argv[0]);
        return 1;
    }

    std::string inpath = argv[1];
    long long   task   = std::atoll(argv[2]);
    std::string outpath = (argc >= 4) ? argv[3]
                                      : ("accum_" + std::to_string(task) + ".bin");

    EngineInput E = readEngineInput(inpath);
    int nstates = (int)E.states.size();

    std::vector<Accum> accums(nstates);

    for (int s = 0; s < nstates; ++s) {
        Params p = E.p;
        p.seed         = E.p.seed + (uint64_t)s;   // distinct stream per state (matches the MEX driver)
        p.index_offset = task * p.N;               // unique photon-index block for this task

        double S_in[4] = {E.states[s][0], E.states[s][1], E.states[s][2], E.states[s][3]};
        transportOneState(p, S_in, E.U_in, E.phase, accums[s]);
    }

    writeAccum(outpath, E.p, accums);

    std::fprintf(stderr, "task %lld: wrote %s (%d states, N=%lld each)\n",
                 task, outpath.c_str(), nstates, (long long)E.p.N);
    return 0;
}
