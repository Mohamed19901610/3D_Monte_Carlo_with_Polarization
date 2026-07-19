# Makefile for the standalone (job-array) executable `polmc`.
#
# Linux / supercomputer (OpenMP multithreading, the default):
#     make
# Run with, e.g.,  OMP_NUM_THREADS=32 ./polmc engine_input.bin $SLURM_ARRAY_TASK_ID
#
# macOS with stock clang (no OpenMP) -- single-threaded build for local testing:
#     make CXX=clang++ OMP=
#
# (The MEX engine is built separately from MATLAB via matlab/build_mex.m.)

CXX ?= g++
OPT ?= -O3 -std=c++17 -Wall
OMP ?= -fopenmp

polmc: main_standalone.cpp engine.cpp io.cpp engine.hpp io.hpp rng.hpp
	$(CXX) $(OPT) $(OMP) main_standalone.cpp engine.cpp io.cpp -o polmc

clean:
	rm -f polmc
