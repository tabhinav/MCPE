#include "mcp/path_generator.hpp"
#include "mcp/rng.hpp"
#include "mcp/stats.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

TEST(GBMPathGeneratorTest, ConstructorThrowsOnInvalidInputs)
{
    const mcp::Market market(100.0, 0.05, 0.02, 0.2);
    constexpr double valid_T = 1.0;
    constexpr std::size_t valid_steps = 10;

    // Invalid number of steps
    EXPECT_THROW(mcp::GBMPathGenerator(market, valid_T, 0), std::invalid_argument);

    // Invalid maturity times: T <= 0, NaN, and infinities
    EXPECT_THROW(mcp::GBMPathGenerator(market, 0.0, valid_steps), std::invalid_argument);
    EXPECT_THROW(mcp::GBMPathGenerator(market, -1.0, valid_steps), std::invalid_argument);
    EXPECT_THROW(mcp::GBMPathGenerator(market, std::numeric_limits<double>::quiet_NaN(), valid_steps),
        std::invalid_argument);
    EXPECT_THROW(mcp::GBMPathGenerator(market, std::numeric_limits<double>::infinity(), valid_steps),
        std::invalid_argument);
    EXPECT_THROW(mcp::GBMPathGenerator(market, -std::numeric_limits<double>::infinity(), valid_steps),
        std::invalid_argument);
}

TEST(GBMPathGeneratorTest, GeneratePathThrowsOnIncorrectSpanSizes)
{
    const mcp::Market market(100.0, 0.05, 0.02, 0.2);
    constexpr double T = 1.0;
    constexpr std::size_t num_steps = 10;
    const mcp::GBMPathGenerator generator(market, T, num_steps);

    mcp::NormalSource source(12345, 67890);

    // 1. z has wrong size (too small and too large)
    {
        std::vector<double> z_small(num_steps - 1);
        std::vector<double> z_large(num_steps + 1);
        std::vector<double> path(num_steps);
        source.fill(z_small);
        source.fill(z_large);

        EXPECT_THROW(generator.generate(z_small, path), std::invalid_argument);
        EXPECT_THROW(generator.generate(z_large, path), std::invalid_argument);
    }

    // 2. path has wrong size (too small and too large)
    {
        std::vector<double> z(num_steps);
        std::vector<double> path_small(num_steps - 1);
        std::vector<double> path_large(num_steps + 1);
        source.fill(z);

        EXPECT_THROW(generator.generate(z, path_small), std::invalid_argument);
        EXPECT_THROW(generator.generate(z, path_large), std::invalid_argument);
    }
}

TEST(GBMPathGeneratorTest, GeneratePathProducesPositivePrices)
{
    const mcp::Market market(100.0, 0.05, 0.02, 0.2);
    constexpr double T = 1.0;
    constexpr std::size_t num_steps = 10;
    const mcp::GBMPathGenerator generator(market, T, num_steps);

    std::vector<double> z(num_steps);
    std::vector<double> path(num_steps);

    mcp::NormalSource source(12345, 67890);
    source.fill(z);

    generator.generate(z, path);

    for (const auto& price : path) {
        EXPECT_GT(price, 0.0);
    }
}

TEST(GBMPathGeneratorTest, DiscountFactorIsCorrect)
{
    const mcp::Market market(100.0, 0.05, 0.02, 0.2);
    constexpr double T = 1.0;
    constexpr std::size_t num_steps = 10;
    const mcp::GBMPathGenerator generator(market, T, num_steps);

    const double expected_discount_factor = 0.951229424500714; // python: math.exp(-0.05)
    EXPECT_DOUBLE_EQ(generator.discount_factor(), expected_discount_factor);
}

TEST(GBMPathGeneratorTest, StepsIsCorrect)
{
    const mcp::Market market(100.0, 0.05, 0.02, 0.2);
    constexpr double T = 1.0;
    constexpr std::size_t num_steps = 10;
    const mcp::GBMPathGenerator generator(market, T, num_steps);

    EXPECT_EQ(generator.steps(), num_steps);
}

TEST(GBMPathGeneratorTest, ZeroShocksGiveDriftOnly) {
    const mcp::Market market(100.0, 0.05, 0.00, 0.2);
    constexpr double T = 1.0;
    constexpr std::size_t num_steps = 1;
    const mcp::GBMPathGenerator generator(market, T, num_steps);

    const std::vector<double> z{0.0};
    std::vector<double> path(num_steps);
    generator.generate(z, path);

    // python: 100*math.exp(0.03)
    EXPECT_NEAR(path[0], 103.04545339535169, 1e-12);
}

TEST(GBMPathGeneratorTest, SingleStepUpShock) {
    const mcp::Market market(100.0, 0.05, 0.00, 0.2);
    constexpr double T = 1.0;
    constexpr std::size_t num_steps = 1;
    const mcp::GBMPathGenerator generator(market, T, num_steps);

    const std::vector<double> z{1.0};
    std::vector<double> path(num_steps);
    generator.generate(z, path);

    // python: 100*math.exp(0.05 - 0.5*0.2**2 + 0.2*1.0) = 100*math.exp(0.23)
    EXPECT_NEAR(path[0], 125.86000099294778, 1e-12);
}

TEST(GBMPathGeneratorTest, SingleStepDownShock) {
    const mcp::Market market(100.0, 0.05, 0.00, 0.2);
    constexpr double T = 1.0;
    constexpr std::size_t num_steps = 1;
    const mcp::GBMPathGenerator generator(market, T, num_steps);

    const std::vector<double> z{-1.0};
    std::vector<double> path(num_steps);
    generator.generate(z, path);

    // python: 100*math.exp(0.05 - 0.5*0.2**2 - 0.2*1.0) = 100*math.exp(-0.17)
    EXPECT_NEAR(path[0], 84.366481659638370, 1e-12);
}

TEST(GBMPathGeneratorTest, ZeroShocksMultiStep) {
    const mcp::Market market(100.0, 0.05, 0.00, 0.2);
    constexpr double T = 1.0;
    constexpr std::size_t num_steps = 12;
    const mcp::GBMPathGenerator generator(market, T, num_steps);

    const std::vector<double> z(num_steps, 0.0);
    std::vector<double> path(num_steps);
    generator.generate(z, path);

    for (std::size_t k = 0; k < num_steps; ++k) {
        SCOPED_TRACE(k);
        const double expected = 100.0 * std::exp(0.03 * static_cast<double>(k + 1) / 12.0);
        EXPECT_NEAR(path[k], expected, 1e-12);
    }
    // python: 100*math.exp(0.03); same S_T as the single-step case, independent of n
    EXPECT_NEAR(path.back(), 103.04545339535169, 1e-12);
}

TEST(GBMPathGeneratorTest, TerminalDistributionMatchesAnalyticalMoments) {
    const mcp::Market market(100.0, 0.05, 0.02, 0.2);
    constexpr double T = 1.0;
    constexpr std::size_t num_steps = 10;
    const mcp::GBMPathGenerator generator(market, T, num_steps);

    constexpr std::size_t num_paths = 100000;
    mcp::NormalSource source(12345, 67890);
    mcp::RunningStats price_stats;
    mcp::RunningStats log_price_stats;

    std::vector<double> z(num_steps);
    std::vector<double> path(num_steps);

    for (std::size_t i = 0; i < num_paths; ++i) {
        source.fill(z);
        generator.generate(z, path);
        const double s_T = path.back();
        price_stats.update(s_T);
        log_price_stats.update(std::log(s_T));
    }

    constexpr double expected_mean = 103.04545339535169;      // 100 * exp(0.03)
    constexpr double expected_log_mean = 4.615170185988091;   // ln(100) + (0.05 - 0.02 - 0.02)
    constexpr double expected_log_variance = 0.04;            // sigma^2 * T

    EXPECT_NEAR(price_stats.mean(), expected_mean, 0.27);
    EXPECT_NEAR(log_price_stats.mean(), expected_log_mean, 0.0026);
    EXPECT_NEAR(log_price_stats.variance(), expected_log_variance, 0.0007);
}

// n = 1 counterpart of TerminalDistributionMatchesAnalyticalMoments (n = 10), with the
// same expected values: together they show the terminal distribution does not depend on n.
TEST(GBMPathGeneratorTest, MultiStepSameTerminalDistribution) {
    const mcp::Market market(100.0, 0.05, 0.02, 0.2);
    constexpr double T = 1.0;
    constexpr std::size_t num_steps = 1;
    const mcp::GBMPathGenerator generator(market, T, num_steps);

    constexpr std::size_t num_paths = 100000;
    mcp::NormalSource source(12345, 67890);
    mcp::RunningStats price_stats;
    mcp::RunningStats log_price_stats;

    std::vector<double> z(num_steps);
    std::vector<double> path(num_steps);

    for (std::size_t i = 0; i < num_paths; ++i) {
        source.fill(z);
        generator.generate(z, path);
        const double s_T = path.back();
        price_stats.update(s_T);
        log_price_stats.update(std::log(s_T));
    }

    constexpr double expected_mean = 103.04545339535169;
    constexpr double expected_log_mean = 4.615170185988091;
    constexpr double expected_log_variance = 0.04;

    EXPECT_NEAR(price_stats.mean(), expected_mean, 0.27);
    EXPECT_NEAR(log_price_stats.mean(), expected_log_mean, 0.0026);
    EXPECT_NEAR(log_price_stats.variance(), expected_log_variance, 0.0007);
}

TEST(GBMPathGeneratorTest, ForwardMatchesAnalytical)
{
    const mcp::Market market { 100.0, 0.05, 0.0, 0.2 };
    const mcp::GBMPathGenerator gtor(market, /*maturity=*/1.0, /*num_steps=*/1);
    EXPECT_NEAR(gtor.forward(), 105.12710963760241, 1e-12);

    const mcp::Market div_market { 100.0, 0.05, 0.02, 0.2 };
    const mcp::GBMPathGenerator div_gtor(div_market, /*maturity=*/1.0, /*num_steps=*/1);
    EXPECT_NEAR(div_gtor.forward(), 103.04545339535169, 1e-12);
}
