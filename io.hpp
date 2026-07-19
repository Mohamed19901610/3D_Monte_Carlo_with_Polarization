// io.hpp
//
// Binary file I/O for the standalone (job-array) path. The MATLAB helper
// writeEngineInput.m writes an "engine input" file (params + phase tables +
// the input Stokes states); the standalone reads it, runs, and writes an
// "accumulator" file that mergeJobResults.m sums across job-array tasks.
//
// All values are stored as native-endian float64 (double). This is fine for
// x86/ARM clusters where the writer (MATLAB) and reader (C++) agree.

#ifndef POLMC_IO_HPP
#define POLMC_IO_HPP

#include "engine.hpp"
#include <string>
#include <vector>

// Everything the standalone needs to run, read from the input file.
struct EngineInput {
    Params p;                              // p.seed = base seed; index_offset set per task
    Phase  phase;
    double U_in[3];
    std::vector<std::vector<double>> states;  // each entry is a 1x4 incident Stokes vector
};

// Read the engine-input file written by writeEngineInput.m. Throws (exits) on error.
EngineInput readEngineInput(const std::string &path);

// Write the per-task accumulator file for all states. mergeJobResults.m reads it.
void writeAccum(const std::string &path, const Params &p, const std::vector<Accum> &accums);

#endif  // POLMC_IO_HPP
