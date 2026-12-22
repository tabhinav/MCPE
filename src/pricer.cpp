#include "mcp/pricer.hpp"
#include "mcp/rng.hpp"
#include "mcp/stats.hpp"
#include <chrono>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace mcp {

PricerConfig MonteCarloPricer::validate_config(PricerConfig config)
{
    if (config.num_paths < 2)
        throw std::invalid_argument("number of paths must be more than 1, to track error");
    return config;
}

MonteCarloPricer::MonteCarloPricer(PricerConfig config)
    : config_(validate_config(config))
{
}

MCResult MonteCarloPricer::price(const GBMPathGenerator& gtor, const Payoff& payoff) const
{
    NormalSource source(config_.seed, 0);
    std::vector<double> z(gtor.steps());
    std::vector<double> path(gtor.steps());

    RunningStats stats;
    using timer = std::chrono::steady_clock;

    const auto start = timer::now();
    for (std::size_t i = 0; i < config_.num_paths; ++i) {
        source.fill(z);
        gtor.generate(z, path);
        stats.update(payoff(path));
    }
    const auto end = timer::now();
    const auto elapsed = std::chrono::duration<double>(end - start).count();

    const double df = gtor.discount_factor();
    const double price = df * stats.mean();
    const double std_error = df * std::sqrt(stats.variance() / static_cast<double>(config_.num_paths));

    constexpr double z95 = 1.959963984540054; // 97.5% standard normal quantile

    const double half_width = z95 * std_error;
    const double ci_low = price - half_width;
    const double ci_high = price + half_width;

    return MCResult { price, std_error, ci_low, ci_high, config_.num_paths, elapsed };
}

}
