#include "mcp/black_scholes.hpp"
#include "mcp/payoff.hpp"
#include "mcp/pricer.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <stdexcept>

namespace {

constexpr double kZ95 = 1.959963984540054;
constexpr double kSpot = 100.0;
constexpr double kStrike = 100.0;
constexpr double kRate = 0.05;
constexpr double kDividend = 0.0;
constexpr double kVolatility = 0.2;
constexpr double kMaturity = 1.0;
constexpr std::size_t kDefaultPaths = 1'000'000;
constexpr std::uint64_t kDefaultSeed = 42;

mcp::Market default_market()
{
    return mcp::Market { kSpot, kRate, kDividend, kVolatility };
}

mcp::PricerConfig default_config(
    std::uint64_t seed = kDefaultSeed,
    std::size_t num_paths = kDefaultPaths,
    mcp::VarianceReduction vr = mcp::VarianceReduction::None)
{
    return mcp::PricerConfig {
        .num_paths = num_paths,
        .seed = seed,
        .vr = vr,
    };
}

} // namespace

TEST(MonteCarloEuropean, CallMatchesBlackScholes)
{
    const auto market = default_market();
    const mcp::GBMPathGenerator gtor(market, kMaturity, /*num_steps=*/1);
    const mcp::EuropeanOption call(kStrike, mcp::OptionType::Call);
    const mcp::MonteCarloPricer pricer(default_config());

    const double bs = mcp::option_price(market, kStrike, kMaturity, mcp::OptionType::Call);
    const mcp::MCResult mc = pricer.price(gtor, call);

    EXPECT_NEAR(bs, 10.4506, 1e-4);
    EXPECT_LT(std::abs(mc.price - bs), 4.0 * mc.std_error);
}

TEST(MonteCarloEuropean, CallStandardErrorMatchesTheory)
{
    const auto market = default_market();
    const mcp::GBMPathGenerator gtor(market, kMaturity, /*num_steps=*/1);
    const mcp::EuropeanOption call(kStrike, mcp::OptionType::Call);
    const mcp::MonteCarloPricer pricer(default_config());

    const mcp::MCResult mc = pricer.price(gtor, call);
    const double expected_se = 0.01472;

    EXPECT_NEAR(mc.std_error, expected_se, 0.02 * expected_se);
}

TEST(MonteCarloEuropean, PutMatchesBlackScholes)
{
    const auto market = default_market();
    const mcp::GBMPathGenerator gtor(market, kMaturity, /*num_steps=*/1);
    const mcp::EuropeanOption put(kStrike, mcp::OptionType::Put);
    const mcp::MonteCarloPricer pricer(default_config());

    const double bs = mcp::option_price(market, kStrike, kMaturity, mcp::OptionType::Put);
    const mcp::MCResult mc = pricer.price(gtor, put);
    const double expected_se = 0.00865;

    EXPECT_NEAR(bs, 5.5735, 1e-4);
    EXPECT_LT(std::abs(mc.price - bs), 4.0 * mc.std_error);
    EXPECT_NEAR(mc.std_error, expected_se, 0.02 * expected_se);
}

TEST(MonteCarloEuropean, ConfidenceIntervalIsConsistent)
{
    const auto market = default_market();
    const mcp::GBMPathGenerator gtor(market, kMaturity, /*num_steps=*/1);
    const mcp::EuropeanOption call(kStrike, mcp::OptionType::Call);
    const mcp::MonteCarloPricer pricer(default_config());

    const double bs = mcp::option_price(market, kStrike, kMaturity, mcp::OptionType::Call);
    const mcp::MCResult mc = pricer.price(gtor, call);

    EXPECT_NEAR(mc.ci_low, mc.price - kZ95 * mc.std_error, 1e-12);
    EXPECT_NEAR(mc.ci_high, mc.price + kZ95 * mc.std_error, 1e-12);
    EXPECT_LE(mc.ci_low, bs);
    EXPECT_GE(mc.ci_high, bs);
}

TEST(MonteCarloEuropean, SameSeedIsReproducible)
{
    const auto market = default_market();
    const mcp::GBMPathGenerator gtor(market, kMaturity, /*num_steps=*/1);
    const mcp::EuropeanOption call(kStrike, mcp::OptionType::Call);
    const mcp::MonteCarloPricer pricer(default_config(42));

    const mcp::MCResult run1 = pricer.price(gtor, call);
    const mcp::MCResult run2 = pricer.price(gtor, call);

    EXPECT_EQ(run1.price, run2.price);
    EXPECT_EQ(run1.std_error, run2.std_error);
}

TEST(MonteCarloEuropean, DifferentSeedDiffers)
{
    const auto market = default_market();
    const mcp::GBMPathGenerator gtor(market, kMaturity, /*num_steps=*/1);
    const mcp::EuropeanOption call(kStrike, mcp::OptionType::Call);
    const mcp::MonteCarloPricer pricer42(default_config(42));
    const mcp::MonteCarloPricer pricer43(default_config(43));

    const mcp::MCResult run42 = pricer42.price(gtor, call);
    const mcp::MCResult run43 = pricer43.price(gtor, call);

    EXPECT_NE(run42.price, run43.price);
}

TEST(MonteCarloEuropean, MultiStepEuropeanAgrees)
{
    const auto market = default_market();
    const mcp::GBMPathGenerator gtor(market, kMaturity, /*num_steps=*/12);
    const mcp::EuropeanOption call(kStrike, mcp::OptionType::Call);
    const mcp::MonteCarloPricer pricer(default_config());

    const double bs = mcp::option_price(market, kStrike, kMaturity, mcp::OptionType::Call);
    const mcp::MCResult mc = pricer.price(gtor, call);

    EXPECT_LT(std::abs(mc.price - bs), 4.0 * mc.std_error);
}

TEST(MonteCarloEuropean, InvalidConfigThrows)
{
    EXPECT_THROW((void)mcp::MonteCarloPricer(default_config(42, /*num_paths=*/0)), std::invalid_argument);
    EXPECT_THROW((void)mcp::MonteCarloPricer(default_config(42, /*num_paths=*/1)), std::invalid_argument);

    // Antithetic variates require an even number of paths >= 4 (at least 2 pairs)
    EXPECT_THROW(
        (void)mcp::MonteCarloPricer(default_config(42, /*num_paths=*/5, mcp::VarianceReduction::Antithetic)),
        std::invalid_argument);
    EXPECT_THROW(
        (void)mcp::MonteCarloPricer(default_config(42, /*num_paths=*/2, mcp::VarianceReduction::Antithetic)),
        std::invalid_argument);
    EXPECT_THROW(
        (void)mcp::MonteCarloPricer(default_config(42, /*num_paths=*/5, mcp::VarianceReduction::Both)),
        std::invalid_argument);
}

TEST(MonteCarloEuropean, ValidBoundaryConfigDoesNotThrow)
{
    EXPECT_NO_THROW(
        (void)mcp::MonteCarloPricer(default_config(42, /*num_paths=*/4, mcp::VarianceReduction::Antithetic)));
    EXPECT_NO_THROW((void)mcp::MonteCarloPricer(default_config(42, /*num_paths=*/4, mcp::VarianceReduction::Antithetic)));
}

TEST(MonteCarloEuropean, MonteCarloPricerTest)
{
    const auto market = default_market();
    const mcp::GBMPathGenerator gtor(market, kMaturity, /*num_steps=*/1);
    const mcp::EuropeanOption call(kStrike, mcp::OptionType::Call);
    const double bs = mcp::option_price(market, kStrike, kMaturity, mcp::OptionType::Call);

    constexpr int kNumTrials = 200;
    constexpr std::size_t kPathsPerTrial = 10'000;
    int covered = 0;

    for (int trial = 0; trial < kNumTrials; ++trial) {
        const auto seed = static_cast<std::uint64_t>(trial + 1);
        const mcp::MonteCarloPricer pricer(default_config(seed, kPathsPerTrial));
        const mcp::MCResult mc = pricer.price(gtor, call);

        if (mc.ci_low <= bs && bs <= mc.ci_high) {
            ++covered;
        }
    }

    const double coverage = static_cast<double>(covered) / static_cast<double>(kNumTrials);
    EXPECT_GE(coverage, 0.90);
    EXPECT_LE(coverage, 0.99);
}
