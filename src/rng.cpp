#include "mcp/rng.hpp"

#include <array>

namespace mcp {

NormalSource::NormalSource(std::uint64_t master_seed, std::uint64_t stream_id)
{
    // [low 32 bits of master_seed, high 32 bits of master_seed,low 32 bits of stream_id, high 32 bits of stream_id]
    auto seed_values = std::array<std::uint32_t, 4> {
        static_cast<std::uint32_t>(master_seed & 0xFFFFFFFF),
        static_cast<std::uint32_t>((master_seed >> 32) & 0xFFFFFFFF),
        static_cast<std::uint32_t>(stream_id & 0xFFFFFFFF),
        static_cast<std::uint32_t>((stream_id >> 32) & 0xFFFFFFFF)
    };

    auto mixer = std::seed_seq(seed_values.begin(), seed_values.end());
    // initialize the Mersenne twister engine with the seed sequence
    engine_.seed(mixer);
}

void NormalSource::fill(std::span<double> out)
{
    for (auto& val : out) {
        val = distribution_(engine_); // generate a random number from the normal distribution and assign it to the output span
    }
}

}  // namespace mcp
