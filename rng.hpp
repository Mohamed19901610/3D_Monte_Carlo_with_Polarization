// rng.hpp
//
// Counter-based random number generator for reproducible parallel Monte Carlo.
//
// Each photon gets its own generator seeded from (global_seed, photon_index),
// so photon i always draws the same stream regardless of how many threads or
// cluster jobs run -- results are reproducible independent of core count.
//
// splitmix64 expands the (seed, index) pair into the 256-bit state of
// xoshiro256** (a fast, high-quality generator). Seeding is cheap, so it is
// fine to construct one Rng per photon.

#ifndef POLMC_RNG_HPP
#define POLMC_RNG_HPP

#include <cstdint>

class Rng {
public:
    // Seed the generator for one photon from the global seed and the photon index.
    Rng(uint64_t global_seed, uint64_t photon_index) {
        // Mix the photon index into the seed, then fill the state with splitmix64.
        uint64_t z = global_seed + photon_index * 0x9E3779B97F4A7C15ULL;
        for (int k = 0; k < 4; ++k) {
            s[k] = splitmix64(z);
        }
    }

    // Uniform random double in the open-closed interval (0, 1].
    double next() {
        uint64_t bits = next_u64();
        // Use the top 53 bits to form a double in (0, 1].
        double u = ((bits >> 11) + 1) * (1.0 / 9007199254740992.0);  // 1/2^53
        return u;
    }

private:
    uint64_t s[4];

    static uint64_t splitmix64(uint64_t &x) {
        x += 0x9E3779B97F4A7C15ULL;
        uint64_t z = x;
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        return z ^ (z >> 31);
    }

    static uint64_t rotl(uint64_t x, int k) {
        return (x << k) | (x >> (64 - k));
    }

    // xoshiro256** core
    uint64_t next_u64() {
        uint64_t result = rotl(s[1] * 5, 7) * 9;
        uint64_t t = s[1] << 17;
        s[2] ^= s[0];
        s[3] ^= s[1];
        s[1] ^= s[2];
        s[0] ^= s[3];
        s[2] ^= t;
        s[3] = rotl(s[3], 45);
        return result;
    }
};

#endif  // POLMC_RNG_HPP
