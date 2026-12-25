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
        throw std::logic_error("VarianceReduction::ControlVariate is not implemented yet");
    case VarianceReduction::Both:
        // Control variate applied to antithetic pair averages.
        throw std::logic_error("VarianceReduction::Both is not implemented yet");
    }
    throw std::logic_error("Unhandled VarianceReduction mode");
}
}
