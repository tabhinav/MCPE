#pragma once
#include "mcp/option_type.hpp"
#include <span>

// TODO: payoff interface
namespace mcp {

// Interface: maps one simulated path to its undiscounted payoff at maturity.
class Payoff {
public:
    virtual ~Payoff() = default;
    // path as produced by GBMPathGenerator::generate; path.back() is S_T.
    [[nodiscard]] virtual double operator()(std::span<const double> path) const = 0;
};

class EuropeanOption final : public Payoff {
private:
    double K_;
    OptionType type_;

    // throws or returns strike price unchanged
    static double validate_strike_price(double K);

public:
    explicit EuropeanOption(double K, OptionType type); // throws if K not finite or <= 0
    [[nodiscard]] double operator()(std::span<const double> path) const override;
};


}