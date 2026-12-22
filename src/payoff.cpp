#include "mcp/payoff.hpp"
#include <cmath>
#include <stdexcept>

// TODO: payoff implementation

namespace mcp {
double EuropeanOption::validate_strike_price(double K)
{
    if (!std::isfinite(K) || K <= 0) {
        throw std::invalid_argument("K must be finite and > 0");
    }
    return K;

}
}

