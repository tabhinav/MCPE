#pragma once

// TODO: black_scholes interface
#include "mcp/market.hpp"

namespace mcp {
    // Enum to represent the type of option: Call or Put
    enum class OptionType { Call, Put };



    double option_price(const Market& market_params, double K, double T, OptionType option_type);
}