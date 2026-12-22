#pragma once

namespace mcp {
    // Type of option: Call or Put. Shared by option_price (Black-Scholes) and the MC payoffs.
    enum class OptionType { Call, Put };
}
