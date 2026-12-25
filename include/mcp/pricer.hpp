#pragma once
#include "mcp/path_generator.hpp"
#include "mcp/payoff.hpp"
#include <cstddef>
#include <cstdint>

namespace mcp {

// Variance-reduction method used by MonteCarloPricer::price().
//   None           : plain Monte Carlo, one independent path per sample.
//   Antithetic     : each normal draw Z is reused as -Z; the two payoffs are averaged
//                    into one sample (negatively correlated pair -> lower variance).
//   ControlVariate : the terminal price S_T, whose mean S0*exp((r-q)T) is known
//                    exactly, corrects each estimate (beta = Cov(Y, S_T) / Var(S_T)).
//   Both           : control variate applied to the antithetic pair averages.
enum class VarianceReduction { None,
    Antithetic,
    ControlVariate,
    Both };

// Settings for one pricing run.
struct PricerConfig {
    // Number of paths simulated (payoff evaluations), whatever the method. Antithetic
    // methods use num_paths / 2 pairs, so every method does the same path work and
    // variance-reduction factors compare like with like. Must be >= 2; even and >= 4
    // for Antithetic and Both.
    std::size_t num_paths;
    // Master seed for the NormalSource; the same seed reproduces the same result exactly.
    std::uint64_t seed;
    // Variance-reduction method; None = plain Monte Carlo (the default).
    VarianceReduction vr = VarianceReduction::None;
};

// Output of one pricing run. Build it with designated initializers (.price = ...):
// positional initialization silently misplaces values if fields are added or reordered.
struct MCResult {
    double price; // discounted Monte Carlo estimate of the option price
    double std_error; // estimated standard error of price (discounted)
    double ci_low, ci_high; // 95% confidence interval: price -/+ 1.96 * std_error
    std::size_t num_paths; // paths simulated, as requested in PricerConfig
    std::size_t num_samples = 0; // samples the SE is computed from: num_paths, or num_paths / 2 for Antithetic and Both
    double seconds; // wall-clock time of the simulation loop only (steady_clock)
    double beta = 0.0; // control-variate coefficient used; 0 when no control variate
};

// Prices an option by Monte Carlo: NormalSource -> GBMPathGenerator -> Payoff -> statistics.
// Stores only its (validated) config; the generator and payoff are passed to price() by
// const reference, so the pricer never holds references that could dangle, and one pricer
// can price several options with the same settings.
class MonteCarloPricer {
private:
    const PricerConfig config_;

    // Throws std::invalid_argument if num_paths < 2, or if Antithetic/Both is chosen and
    // num_paths is odd or < 4; otherwise returns config unchanged.
    static PricerConfig validate_config(PricerConfig config);

    // One helper per method; price() dispatches to them. Each creates its own random
    // stream (stream 0 of config_.seed) and its own statistics.
    // Plain Monte Carlo: one independent path per sample.
    [[nodiscard]] MCResult price_plain(const GBMPathGenerator& gtor, const Payoff& payoff) const;
    [[nodiscard]] MCResult price_antithetic(const GBMPathGenerator& gtor, const Payoff& payoff) const;
    [[nodiscard]] MCResult price_control_variate(const GBMPathGenerator& gtor, const Payoff& payoff) const;
    [[nodiscard]] MCResult price_both(const GBMPathGenerator& gtor, const Payoff& payoff) const;

public:
    explicit MonteCarloPricer(PricerConfig config);

    // Runs config_.num_paths paths with the method in config_.vr and returns the discounted
    // price, standard error, 95% CI and timing. Deterministic for a given config.
    [[nodiscard]] MCResult price(const GBMPathGenerator& gtor, const Payoff& payoff) const;
};
}
