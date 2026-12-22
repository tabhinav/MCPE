#pragma once
#include "mcp/path_generator.hpp"
#include "mcp/payoff.hpp"
#include <cstddef>
#include <cstdint>

namespace mcp {
struct PricerConfig {
    std::size_t num_paths;
    std::uint64_t seed;
    // will add more fields as part of later milestones
};

struct MCResult {
    double price;
    double std_error;
    double ci_low, ci_high;
    std::size_t num_paths;
    double seconds;
};

class MonteCarloPricer {
private:
    const PricerConfig config_;

    static PricerConfig validate_config(PricerConfig config);

public:
    explicit MonteCarloPricer(PricerConfig config);
    [[nodiscard]] MCResult price(const GBMPathGenerator& gtor, const Payoff& payoff) const;
};
}
