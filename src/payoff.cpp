#include "mcp/payoff.hpp"
#include <cmath>
#include <stdexcept>
#include <algorithm>

namespace mcp {
double EuropeanOption::validate_strike_price(double K)
{
    if (!std::isfinite(K) || K <= 0) {
        throw std::invalid_argument("K must be finite and > 0");
    }
    return K;
}

EuropeanOption::EuropeanOption(double K, OptionType type)
    : K_(validate_strike_price(K))
    , type_(type)
{
}

double EuropeanOption::operator()(std::span<const double> path) const
{
    if (path.empty()) throw std::invalid_argument("Path must be non-empty");
    const double S_T = path.back();

    if (type_ == OptionType::Call) return std::max(S_T - K_, 0.0);
    else return std::max(K_ - S_T, 0.0); // Put Option
}
}
