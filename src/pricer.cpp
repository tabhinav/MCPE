#include "mcp/pricer.hpp"
#include "mcp/rng.hpp"
#include "mcp/stats.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <functional>
#include <stdexcept>
#include <vector>

namespace mcp {

PricerConfig MonteCarloPricer::validate_config(PricerConfig config)
{
    // A standard error needs at least two samples (sample variance divides by n - 1).
    if (config.num_paths < 2)
        throw std::invalid_argument("num_paths must be >= 2 to estimate a standard error");
    // Antithetic methods simulate paths in pairs (Z, -Z): num_paths must split into
    // whole pairs, and at least 2 pairs are needed for a standard error.
    if (config.vr == VarianceReduction::Antithetic || config.vr == VarianceReduction::Both) {
        if (config.num_paths % 2 != 0 || config.num_paths < 4)
            throw std::invalid_argument("num_paths must be even and >= 4 for antithetic variates");
    }
    return config;
}

MonteCarloPricer::MonteCarloPricer(PricerConfig config)
    : config_(validate_config(config))
{
}

// Plain Monte Carlo: each of the num_paths samples is one independent path, so one draw
// of normals Z gives one path and one payoff.
MCResult MonteCarloPricer::price_plain(const GBMPathGenerator& gtor, const Payoff& payoff) const
{
    // Stream 0 of the master seed (M5 will use one stream per block of paths).
    NormalSource source(config_.seed, 0);
    RunningStats stats; // undiscounted payoffs; discounting is applied once at the end

    // Buffers allocated once and reused for every path: nothing allocates in the loop.
    std::vector<double> z(gtor.steps());
    std::vector<double> path(gtor.steps());

    // Time only the simulation loop; steady_clock never jumps (system_clock can).
    using timer = std::chrono::steady_clock;
    const auto start = timer::now();
    for (std::size_t i = 0; i < config_.num_paths; ++i) {
        source.fill(z);
        gtor.generate(z, path);
        stats.update(payoff(path));
    }
    const auto end = timer::now();
    const auto elapsed = std::chrono::duration<double>(end - start).count();

    // e^{-rT} is the same for every path, so discounting the mean (and scaling the
    // standard deviation by the same constant) equals discounting each payoff.
    const double df = gtor.discount_factor();
    const double price = df * stats.mean();
    const double std_error = df * std::sqrt(stats.variance() / static_cast<double>(config_.num_paths));

    constexpr double z95 = 1.959963984540054; // 97.5% standard normal quantile

    const double half_width = z95 * std_error;
    const double ci_low = price - half_width;
    const double ci_high = price + half_width;

    // Plain MC: every path is one sample, so num_samples == num_paths and no beta.
    return MCResult { .price = price, .std_error = std_error, .ci_low = ci_low, .ci_high = ci_high, .num_paths = config_.num_paths, .num_samples = config_.num_paths, .seconds = elapsed, .beta = 0.0 };
}

MCResult MonteCarloPricer::price_antithetic(const GBMPathGenerator& gtor, const Payoff& payoff) const
{
    // Stream 0 of the master seed (M5 will use one stream per block of paths).
    NormalSource source(config_.seed, 0);
    RunningStats stats; // undiscounted payoffs; discounting is applied once at the end

    // Buffers allocated once and reused for every path: nothing allocates in the loop.
    std::vector<double> z(gtor.steps());
    std::vector<double> path(gtor.steps());

    const std::size_t num_pairs = config_.num_paths / 2; // N = paths simulated, so N/2 pairs
    using timer = std::chrono::steady_clock;
    const auto start = timer::now();
    for (std::size_t i = 0; i < num_pairs; ++i) {
        source.fill(z);
        gtor.generate(z, path);
        const double y_plus = payoff(path);
        // negate z
        std::ranges::transform(z, z.begin(), std::negate { });
        gtor.generate(z, path);
        const double y_minus = payoff(path);

        stats.update((y_plus + y_minus) * 0.5);
    }
    const auto end = timer::now();
    const auto elapsed = std::chrono::duration<double>(end - start).count();

    // e^{-rT} is the same for every path, so discounting the mean (and scaling the
    // standard deviation by the same constant) equals discounting each payoff.
    const double df = gtor.discount_factor();
    const double price = df * stats.mean();
    const double s_pair = std::sqrt(stats.variance()); // s.d. of the pair averages
    const double std_error = df * s_pair / std::sqrt(static_cast<double>(num_pairs)); // SE = df * s_pair / sqrt(N/2)

    constexpr double z95 = 1.959963984540054; // 97.5% standard normal quantile

    const double half_width = z95 * std_error;
    const double ci_low = price - half_width;
    const double ci_high = price + half_width;

    return MCResult { .price = price, .std_error = std_error, .ci_low = ci_low, .ci_high = ci_high, .num_paths = config_.num_paths, .num_samples = num_pairs, .seconds = elapsed, .beta = 0.0 };
}

// Control variate on the terminal price X = S_T, whose risk-neutral mean is known exactly:
// E[X] = F = S0 * exp((r - q) * T) (gtor.forward()). With Y = payoff on the same paths:
//   price = df * ( mean(Y) - beta * (mean(X) - F) ),   beta = Cov(Y, X) / Var(X).
// Unbiased for any fixed beta, since E[mean(X) - F] = 0; estimating beta from the same paths
// adds a bias of order 1/N (negligible here). Variance falls by 1 / (1 - rho^2), where rho is
// the correlation of Y and X: about 6.9x for the ATM call, 2.4x for the put.
MCResult MonteCarloPricer::price_control_variate(const GBMPathGenerator& gtor, const Payoff& payoff) const
{
    // Stream 0 of the master seed (M5 will use one stream per block of paths).
    NormalSource source(config_.seed, 0);
    RunningCovariance cov; // pairs (S_T, payoff), undiscounted; discounting is applied once at the end

    // Buffers allocated once and reused for every path: nothing allocates in the loop.
    std::vector<double> z(gtor.steps());
    std::vector<double> path(gtor.steps());

    // Time only the simulation loop; steady_clock never jumps (system_clock can).
    using timer = std::chrono::steady_clock;
    const auto start = timer::now();
    for (std::size_t i = 0; i < config_.num_paths; ++i) {
        source.fill(z);
        gtor.generate(z, path);
        const double y = payoff(path);
        const double x = path.back();
        cov.update(x, y);
    }
    const auto end = timer::now();
    const auto elapsed = std::chrono::duration<double>(end - start).count();

    // e^{-rT} is the same for every path, so discounting the mean (and scaling the
    // standard deviation by the same constant) equals discounting each payoff.
    const double df = gtor.discount_factor();

    // Optimal coefficient beta = Cov(Y, X) / Var(X): the slope of regressing payoff on S_T.
    // If sigma = 0, every path ends at the forward, Var(X) = 0 and the control carries no
    // information: fall back to plain MC (beta = 0) instead of dividing 0 by 0.
    const double beta = cov.var_x() > 0.0 ? cov.covariance() / cov.var_x() : 0.0;

    const double price = df * (cov.mean_y() - beta * (cov.mean_x() - gtor.forward()));
    // Residual variance Var(Y - beta X) = Var(Y) - beta Cov(Y, X) = Var(Y)(1 - rho^2).
    // Clamped at 0: with near-perfect correlation, rounding could make it slightly negative.
    const double residual_var = std::max(0.0, cov.var_y() - beta * cov.covariance());

    const double std_error = df * std::sqrt(residual_var / static_cast<double>(config_.num_paths));

    constexpr double z95 = 1.959963984540054; // 97.5% standard normal quantile

    const double half_width = z95 * std_error;
    const double ci_low = price - half_width;
    const double ci_high = price + half_width;

    // Each path is one sample, so num_samples == num_paths; beta is reported in the result.
    return MCResult { .price = price, .std_error = std_error, .ci_low = ci_low, .ci_high = ci_high, .num_paths = config_.num_paths, .num_samples = config_.num_paths, .seconds = elapsed, .beta = beta };
}
// Antithetic variates combined with the control variate: each normal draw Z gives a pair of
// paths (Z, -Z), and the control-variate correction is applied to the PAIR AVERAGES:
//   X = (S_T(Z) + S_T(-Z)) / 2,  Y = (payoff(Z) + payoff(-Z)) / 2,
//   price = df * ( mean(Y) - beta * (mean(X) - F) ),  beta = Cov(Y, X) / Var(X),
// over num_paths / 2 independent pair samples. E[X] is still F = S0 * exp((r - q) * T), since
// S_T(Z) and S_T(-Z) each have mean F.
// The effects compound: antithetic averaging cancels the part of the payoff that is odd in Z
// (mostly its linear dependence on the shock); what remains is the symmetric curvature from
// the payoff's kink, which is strongly correlated with the symmetric pair average of S_T, so
// the control removes most of it. Measured VRF ~28.6 (call) and ~9.9 (put): more than the
// product of the two methods alone (~13.8 and ~4.1).
MCResult MonteCarloPricer::price_both(const GBMPathGenerator& gtor, const Payoff& payoff) const
{
    // Stream 0 of the master seed (M5 will use one stream per block of paths).
    NormalSource source(config_.seed, 0);
    RunningCovariance cov; // pair averages (S_T, payoff), undiscounted; discounting is applied once at the end

    // Buffers allocated once and reused for every path: nothing allocates in the loop.
    std::vector<double> z(gtor.steps());
    std::vector<double> path(gtor.steps());

    const std::size_t num_pairs = config_.num_paths / 2; // N = paths simulated, so N/2 pairs

    // Time only the simulation loop; steady_clock never jumps (system_clock can).
    using timer = std::chrono::steady_clock;
    const auto start = timer::now();
    for (std::size_t i = 0; i < num_pairs; ++i) {
        source.fill(z);
        gtor.generate(z, path);
        const double y_plus = payoff(path);
        const double x_plus = path.back();
        // Negate z: -Z is also standard normal, giving the mirror-image path.
        std::ranges::transform(z, z.begin(), std::negate { });
        gtor.generate(z, path);
        const double y_minus = payoff(path);
        const double x_minus = path.back();

        cov.update(0.5 * (x_plus + x_minus), 0.5 * (y_plus + y_minus));
    }
    const auto end = timer::now();
    const auto elapsed = std::chrono::duration<double>(end - start).count();

    // e^{-rT} is the same for every path, so discounting the mean (and scaling the
    // standard deviation by the same constant) equals discounting each payoff.
    const double df = gtor.discount_factor();

    // Optimal coefficient beta = Cov(Y, X) / Var(X): the slope of regressing the pair-averaged
    // payoff on the pair-averaged S_T (whose mean is still F). Differs from the CV-only beta
    // (~2.5 vs ~0.67 for the ATM call) because the control is now the symmetric part of S_T.
    // If sigma = 0, every path ends at the forward, Var(X) = 0 and the control carries no
    // information: fall back to plain MC (beta = 0) instead of dividing 0 by 0.
    const double beta = cov.var_x() > 0.0 ? cov.covariance() / cov.var_x() : 0.0;

    const double price = df * (cov.mean_y() - beta * (cov.mean_x() - gtor.forward()));
    // Residual variance Var(Y - beta X) = Var(Y) - beta Cov(Y, X) = Var(Y)(1 - rho^2).
    // Clamped at 0: with near-perfect correlation, rounding could make it slightly negative.
    const double residual_var = std::max(0.0, cov.var_y() - beta * cov.covariance());

    const double std_error = df * std::sqrt(residual_var / static_cast<double>(num_pairs));

    constexpr double z95 = 1.959963984540054; // 97.5% standard normal quantile

    const double half_width = z95 * std_error;
    const double ci_low = price - half_width;
    const double ci_high = price + half_width;

    // Each pair is one sample, so num_samples == num_paths / 2; beta is reported in the result.
    return MCResult { .price = price, .std_error = std_error, .ci_low = ci_low, .ci_high = ci_high, .num_paths = config_.num_paths, .num_samples = num_pairs, .seconds = elapsed, .beta = beta };
}

// Dispatches once, before any simulation loop, to the helper for the chosen method, so
// the hot loops contain no per-path branching on the method.
MCResult MonteCarloPricer::price(const GBMPathGenerator& gtor, const Payoff& payoff) const
{
    switch (config_.vr) {
    case VarianceReduction::None:
        // Plain Monte Carlo.
        return price_plain(gtor, payoff);
    case VarianceReduction::Antithetic:
        // Antithetic variates: pairs (Z, -Z), one averaged sample per pair.
        return price_antithetic(gtor, payoff);
    case VarianceReduction::ControlVariate:
        // Control variate on S_T: known mean S0*exp((r-q)T).
        return price_control_variate(gtor, payoff);
    case VarianceReduction::Both:
        // Control variate applied to antithetic pair averages.
        return price_both(gtor, payoff);
    }
    throw std::logic_error("Unhandled VarianceReduction mode");
}
}
