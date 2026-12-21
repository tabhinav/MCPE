#include "mcp/black_scholes.hpp"
#include "mcp/market.hpp"
#include <cmath>
#include <stdexcept>

// Function to calculate the option price using the Black-Scholes formula
// K: strike price, T: time to maturity in years, is_call: true for call option, false for put option
// For N, using erfc since the erf form loses all relative accuracy in the far left tail because of cancellation
// Call payoff formula = 𝑆𝑒−𝑞(𝑇−𝑡)𝑁(𝑑1)−𝐾𝑒−𝑟(𝑇−𝑡)𝑁(𝑑2)
// Put payoff formula = 𝐾𝑒−𝑟(𝑇−𝑡)𝑁(−𝑑2)−𝑆𝑒−𝑞(𝑇−𝑡)𝑁(−𝑑1)
namespace mcp {

double option_price(const Market& market_params, double K, double T, mcp::OptionType option_type) {
    const double stock = market_params.stock_val();
    const double r = market_params.interest_rate_val();
    const double q = market_params.div_yield_val();
    const double sigma = market_params.sigma_val();


    // check K and T for isfinite to account for NaN and infinity values
    if (!std::isfinite(K) || !std::isfinite(T)) {
        throw std::invalid_argument("K and T must be finite.");
    }
    if (K <= 0.0 || T < 0.0) {
        throw std::invalid_argument("K must be positive and T must be non-negative.");
    }
    const double sqrt_T = std::sqrt(T);
    if (sigma * sqrt_T == 0.0) {
        // Handle the case where sigma * sqrt(T) is zero to avoid division by zero
        if (option_type == mcp::OptionType::Put) {
            return std::max(K * std::exp(-r * T) - stock * std::exp(-q * T), 0.0);
        }
        return std::max(stock * std::exp(-q * T) - K * std::exp(-r * T), 0.0);
    }
    const double log_moneyness = std::log(stock / K) + (r - q) * T;
    
    const double d1 = (log_moneyness + 0.5 * sigma * sigma * T) / (sigma * sqrt_T);
    const double d2 = d1 - sigma * sqrt_T;

    if (option_type == mcp::OptionType::Put) {
        return K * std::exp(-r * T) * 0.5 * std::erfc(d2 / std::sqrt(2.0))
             - stock * std::exp(-q * T) * 0.5 * std::erfc(d1 / std::sqrt(2.0));

    }

    return stock * std::exp(-q * T) * 0.5 * std::erfc(-d1 / std::sqrt(2.0))
         - K * std::exp(-r * T) * 0.5 * std::erfc(-d2 / std::sqrt(2.0));
    }
}
 // namespace mcp