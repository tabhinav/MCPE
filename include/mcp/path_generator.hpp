#pragma once

#include "mcp/market.hpp"
#include <cstddef>
#include <span>

namespace mcp {

// Exact GBM path generator for risk-neutral GBM with continuous dividend yield.
// The generator is stateless and thread-safe, so one generator can be shared by several threads
class GBMPathGenerator {
private:
    const double T_;
    const std::size_t num_steps_;
    const double delta_;
    const double log_stock_val_;
    const double drift_per_step_;
    const double volatility_per_step_;
    const double discount_factor_;
    const double forward_;

    // throws or returns T unchanged
    static double validated_maturity(double T);
    // throws or returns num_steps unchanged
    static std::size_t validated_num_steps(std::size_t num_steps);

public:
    GBMPathGenerator(const Market& market_params, double T, std::size_t num_steps);

    [[nodiscard]] double discount_factor() const noexcept
    {
        return discount_factor_;
    }

    [[nodiscard]] std::size_t steps() const noexcept
    {
        return num_steps_;
    }
    // Forward price S0 * exp((r - q) * T): the exact risk-neutral mean of S_T (control-variate target).
    [[nodiscard]] double forward() const noexcept
    {
        return forward_;
    }

    /*
    Simulates one GBM path under the risk-neutral measure from standard normal shocks.
    Requires z.size() == steps() and path.size() == steps(); throws std::invalid_argument otherwise.
    On return, path[i] is the price at t_(i+1) = (i+1)*dt, so path.back() is S_T; S0 is not stored.
    Each step is the exact log-space solution, so there is no discretisation error for any number of steps.
    const and without mutable state, so one generator can be shared by several threads.
    */
    void generate(std::span<const double> z, std::span<double> path) const;
};
}
