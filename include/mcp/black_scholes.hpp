#pragma once

#include "mcp/market.hpp"

namespace mcp {
    // Enum to represent the type of option: Call or Put
    enum class OptionType { Call, Put };

    // Black-Scholes price of a European call/put, with continuous dividend yield.
    // Input parameters:
    // - market_params: Market parameters (S0, r, q, sigma); validated by the Market constructor
    // - K: Strike price (must be positive)
    // - T: Time to maturity in years (must be non-negative)
    // - option_type: Type of option (Call or Put)
    // Returns the option price as a double.
    // Throws std::invalid_argument if K or T is NaN or +-Inf, if K <= 0, or if T < 0.
    // Edge case: if sigma * sqrt(T) == 0 (sigma == 0 or T == 0), returns the discounted
    // intrinsic value on the forward:
    //   Call: max(S0*exp(-q*T) - K*exp(-r*T), 0)
    //   Put:  max(K*exp(-r*T) - S0*exp(-q*T), 0)
    [[nodiscard]] double option_price(const Market& market_params, double K, double T, OptionType option_type);
}
