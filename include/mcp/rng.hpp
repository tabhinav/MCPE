#pragma once
#include <cstdint>
#include <random>
#include <span>

// TODO: rng interface

namespace mcp {
class NormalSource {
private:
    std::mt19937_64 engine_; // Mersenne twister engine for generating random numbers
    std::normal_distribution<double> distribution_ {0.0, 1.0}; // normal distribution generator

public:
    // master_seed is used to initialize the random number generator, stream_id is used to create different streams of random numbers
    NormalSource(std::uint64_t master_seed, std::uint64_t stream_id);

    // Copy constructor and assignment operator are deleted to prevent copying of the NormalSource object
    NormalSource(const NormalSource&) = delete;
    NormalSource& operator=(const NormalSource&) = delete;
    // Move constructor and assignment operator are defaulted to allow moving of the NormalSource object
    NormalSource(NormalSource&&) = default;
    NormalSource& operator=(NormalSource&&) = default;

    // we use span because it allows us to pass in a view of an array or vector without copying the data
    void fill(std::span<double> out);
};
}
