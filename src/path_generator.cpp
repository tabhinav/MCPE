#include "mcp/path_generator.hpp"

#include <cmath>
#include <stdexcept>

namespace mcp {

double GBMPathGenerator::validated_maturity(double T)
{ // throws or returns T unchanged
    if (!std::isfinite(T) || T <= 0.0)
        throw std::invalid_argument("T must be finite and > 0");
    return T;

}


std::size_t GBMPathGenerator::validated_num_steps(std::size_t num_steps)
{ // throws or returns num_steps unchanged
    if (num_steps == 0)
        throw std::invalid_argument("num_steps must be > 0");
    return num_steps;
}

GBMPathGenerator::GBMPathGenerator(const Market& market_params, double T, std::size_t num_steps)
    : T_(validated_maturity(T))
    , num_steps_(validated_num_steps(num_steps))
    , delta_(T_ / static_cast<double>(num_steps_))
    , log_stock_val_(std::log(market_params.stock_val()))
    , drift_per_step_((market_params.interest_rate_val() - market_params.div_yield_val() - 0.5 * market_params.sigma_val() * market_params.sigma_val()) * delta_)
    , volatility_per_step_(market_params.sigma_val() * std::sqrt(delta_))
    , discount_factor_(std::exp(-market_params.interest_rate_val() * T_))
    , forward_(market_params.stock_val() * std::exp((market_params.interest_rate_val() - market_params.div_yield_val()) * T_))
{
}

void GBMPathGenerator::generate(std::span<const double> z, std::span<double> path) const
{
    // The size of z must be equal to num_steps, and the size of path must be equal to num_steps
    if (z.size() != num_steps_ || path.size() != num_steps_) {
        throw std::invalid_argument("Input span sizes do not match the number of steps.");
    }
    double log_price = log_stock_val_;
    for (std::size_t i = 0; i < num_steps_; ++i) {
        log_price += drift_per_step_ + volatility_per_step_ * z[i];
        path[i] = std::exp(log_price);
    }
}

}  // namespace mcp
