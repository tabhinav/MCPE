#include "mcp/black_scholes.hpp"
#include "mcp/market.hpp"
#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace {

// Standard normal cumulative distribution function:
// Phi(x) = 0.5 * erfc(-x / sqrt(2))
double norm_cdf(double x) noexcept {
    constexpr double inv_sqrt2 = 1.0 / std::numbers::sqrt2;
    return 0.5 * std::erfc(-x * inv_sqrt2);
}

}  // namespace
namespace mcp {

double option_price(const Market& market_params, double K, double T, OptionType option_type) {
    const double stock = market_params.stock_val();
    const double r = market_params.interest_rate_val();
    const double q = market_params.div_yield_val();
    const double sigma = market_params.sigma_val();

    // Check K and T for isfinite to account for NaN and infinity values
    if (!std::isfinite(K) || !std::isfinite(T)) {
        throw std::invalid_argument("K and T must be finite.");
    }
    if (K <= 0.0 || T < 0.0) {
        throw std::invalid_argument("K must be positive and T must be non-negative.");
    }

    const double df_r = std::exp(-r * T);
    const double df_q = std::exp(-q * T);
    const double vol_sqrt_t = sigma * std::sqrt(T);

    if (vol_sqrt_t == 0.0) {
        // Handle the case where sigma * sqrt(T) is zero to avoid division by zero
        // returns discounted intrinsic on the forward
        if (option_type == OptionType::Put) {
            return std::max(K * df_r - stock * df_q, 0.0);
        }
        return std::max(stock * df_q - K * df_r, 0.0);
    }

    const double log_moneyness = std::log(stock / K) + (r - q) * T;
    const double d1 = (log_moneyness + 0.5 * vol_sqrt_t * vol_sqrt_t) / vol_sqrt_t;
    const double d2 = d1 - vol_sqrt_t;

    if (option_type == OptionType::Put) {
        return K * df_r * norm_cdf(-d2) - stock * df_q * norm_cdf(-d1);
    }

    return stock * df_q * norm_cdf(d1) - K * df_r * norm_cdf(d2);
}

}  // namespace mcp
