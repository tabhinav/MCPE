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
double measure_coverage(
    mcp::OptionType type,
    mcp::VarianceReduction vr = mcp::VarianceReduction::None,
    int num_trials = 200,
    std::size_t paths_per_trial = 10'000)
{
    const auto market = default_market();
    const mcp::GBMPathGenerator gtor(market, kMaturity, /*num_steps=*/1);
    const mcp::EuropeanOption option(kStrike, type);
    const double bs = mcp::option_price(market, kStrike, kMaturity, type);

    int covered = 0;
    for (int trial = 0; trial < num_trials; ++trial) {
        const auto seed = static_cast<std::uint64_t>(trial + 1);
        const mcp::MonteCarloPricer pricer(default_config(seed, paths_per_trial, vr));
        const mcp::MCResult mc = pricer.price(gtor, option);

        if (mc.ci_low <= bs && bs <= mc.ci_high) {
            ++covered;
        }
    }

    return static_cast<double>(covered) / static_cast<double>(num_trials);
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
        (void)mcp::MonteCarloPricer(default_config(42, /*num_paths=*/2, mcp::VarianceReduction::Both)),
        std::invalid_argument);
    EXPECT_THROW(
        (void)mcp::MonteCarloPricer(default_config(42, /*num_paths=*/5, mcp::VarianceReduction::Both)),
        std::invalid_argument);
}

TEST(MonteCarloEuropean, ValidBoundaryConfigDoesNotThrow)
{
    // Smallest valid antithetic configuration: 4 paths = 2 pairs, for both antithetic methods.
    EXPECT_NO_THROW(
        (void)mcp::MonteCarloPricer(default_config(42, /*num_paths=*/4, mcp::VarianceReduction::Antithetic)));
    EXPECT_NO_THROW(
        (void)mcp::MonteCarloPricer(default_config(42, /*num_paths=*/4, mcp::VarianceReduction::Both)));
}

TEST(MonteCarloEuropean, PlainCoverage)
{
    const double call_coverage = measure_coverage(mcp::OptionType::Call);
    EXPECT_GE(call_coverage, 0.90);
    EXPECT_LE(call_coverage, 0.99);

    const double put_coverage = measure_coverage(mcp::OptionType::Put);
    EXPECT_GE(put_coverage, 0.90);
    EXPECT_LE(put_coverage, 0.99);
}

TEST(MonteCarloEuropean, AntitheticCallMatchesBlackScholes)
{
    const auto market = default_market();
    const mcp::GBMPathGenerator gtor(market, kMaturity, /*num_steps=*/1);
    const mcp::EuropeanOption call(kStrike, mcp::OptionType::Call);
    const mcp::MonteCarloPricer pricer(
        default_config(kDefaultSeed, kDefaultPaths, mcp::VarianceReduction::Antithetic));

    const double bs = mcp::option_price(market, kStrike, kMaturity, mcp::OptionType::Call);
    const mcp::MCResult mc = pricer.price(gtor, call);

    EXPECT_LT(std::abs(mc.price - bs), 4.0 * mc.std_error);
}

TEST(MonteCarloEuropean, AntitheticPutMatchesBlackScholes)
{
    const auto market = default_market();
    const mcp::GBMPathGenerator gtor(market, kMaturity, /*num_steps=*/1);
    const mcp::EuropeanOption put(kStrike, mcp::OptionType::Put);
    const mcp::MonteCarloPricer pricer(
        default_config(kDefaultSeed, kDefaultPaths, mcp::VarianceReduction::Antithetic));

    const double bs = mcp::option_price(market, kStrike, kMaturity, mcp::OptionType::Put);
    const mcp::MCResult mc = pricer.price(gtor, put);

    EXPECT_LT(std::abs(mc.price - bs), 4.0 * mc.std_error);
}

TEST(MonteCarloEuropean, AntitheticCallStandardError)
{
    const auto market = default_market();
    const mcp::GBMPathGenerator gtor(market, kMaturity, /*num_steps=*/1);
    const mcp::EuropeanOption call(kStrike, mcp::OptionType::Call);
    const mcp::MonteCarloPricer pricer(
        default_config(kDefaultSeed, kDefaultPaths, mcp::VarianceReduction::Antithetic));

    const mcp::MCResult mc = pricer.price(gtor, call);

    EXPECT_GE(mc.std_error, 0.01008);
    EXPECT_LE(mc.std_error, 0.01070);
}

TEST(MonteCarloEuropean, AntitheticPutStandardError)
{
    const auto market = default_market();
    const mcp::GBMPathGenerator gtor(market, kMaturity, /*num_steps=*/1);
    const mcp::EuropeanOption put(kStrike, mcp::OptionType::Put);
    const mcp::MonteCarloPricer pricer(
        default_config(kDefaultSeed, kDefaultPaths, mcp::VarianceReduction::Antithetic));

    const mcp::MCResult mc = pricer.price(gtor, put);

    EXPECT_GE(mc.std_error, 0.00641);
    EXPECT_LE(mc.std_error, 0.00681);
}

TEST(MonteCarloEuropean, AntitheticVarianceReductionFactor)
{
    const auto market = default_market();
    const mcp::GBMPathGenerator gtor(market, kMaturity, /*num_steps=*/1);
    const mcp::EuropeanOption call(kStrike, mcp::OptionType::Call);
    const mcp::EuropeanOption put(kStrike, mcp::OptionType::Put);

    const mcp::MonteCarloPricer plain_pricer(
        default_config(kDefaultSeed, kDefaultPaths, mcp::VarianceReduction::None));
    const mcp::MonteCarloPricer anti_pricer(
        default_config(kDefaultSeed, kDefaultPaths, mcp::VarianceReduction::Antithetic));

    const mcp::MCResult plain_call = plain_pricer.price(gtor, call);
    const mcp::MCResult anti_call = anti_pricer.price(gtor, call);
    const double call_se_ratio = plain_call.std_error / anti_call.std_error;
    const double call_vrf = call_se_ratio * call_se_ratio;

    EXPECT_GE(call_vrf, 1.8);
    EXPECT_LE(call_vrf, 2.2);

    const mcp::MCResult plain_put = plain_pricer.price(gtor, put);
    const mcp::MCResult anti_put = anti_pricer.price(gtor, put);
    const double put_se_ratio = plain_put.std_error / anti_put.std_error;
    const double put_vrf = put_se_ratio * put_se_ratio;

    EXPECT_GE(put_vrf, 1.5);
    EXPECT_LE(put_vrf, 1.9);
}

TEST(MonteCarloEuropean, AntitheticReportsPairsAsSamples)
{
    const auto market = default_market();
    const mcp::GBMPathGenerator gtor(market, kMaturity, /*num_steps=*/1);
    const mcp::EuropeanOption call(kStrike, mcp::OptionType::Call);
    const mcp::MonteCarloPricer pricer(
        default_config(kDefaultSeed, kDefaultPaths, mcp::VarianceReduction::Antithetic));

    const mcp::MCResult mc = pricer.price(gtor, call);

    EXPECT_EQ(mc.num_paths, kDefaultPaths);
    EXPECT_EQ(mc.num_samples, kDefaultPaths / 2);
    EXPECT_EQ(mc.beta, 0.0);
}

TEST(MonteCarloEuropean, AntitheticCoverage)
{
    const double call_coverage = measure_coverage(mcp::OptionType::Call, mcp::VarianceReduction::Antithetic);
    EXPECT_GE(call_coverage, 0.90);
    EXPECT_LE(call_coverage, 0.99);

    const double put_coverage = measure_coverage(mcp::OptionType::Put, mcp::VarianceReduction::Antithetic);
    EXPECT_GE(put_coverage, 0.90);
    EXPECT_LE(put_coverage, 0.99);
}

TEST(MonteCarloEuropean, AntitheticSameSeedReproducible)
{
    const auto market = default_market();
    const mcp::GBMPathGenerator gtor(market, kMaturity, /*num_steps=*/1);
    const mcp::EuropeanOption call(kStrike, mcp::OptionType::Call);
    const mcp::MonteCarloPricer pricer(
        default_config(kDefaultSeed, kDefaultPaths, mcp::VarianceReduction::Antithetic));

    const mcp::MCResult run1 = pricer.price(gtor, call);
    const mcp::MCResult run2 = pricer.price(gtor, call);

    EXPECT_EQ(run1.price, run2.price);
    EXPECT_EQ(run1.std_error, run2.std_error);
}
TEST(MonteCarloEuropean, ControlVariateCallMatchesBlackScholes)
{
    const auto market = default_market();
    const mcp::GBMPathGenerator gtor(market, kMaturity, /*num_steps=*/1);
    const mcp::EuropeanOption call(kStrike, mcp::OptionType::Call);
    const mcp::MonteCarloPricer pricer(
        default_config(kDefaultSeed, kDefaultPaths, mcp::VarianceReduction::ControlVariate));

    const double bs = mcp::option_price(market, kStrike, kMaturity, mcp::OptionType::Call);
    const mcp::MCResult mc = pricer.price(gtor, call);

    EXPECT_LT(std::abs(mc.price - bs), 4.0 * mc.std_error);
}

TEST(MonteCarloEuropean, ControlVariatePutMatchesBlackScholes)
{
    const auto market = default_market();
    const mcp::GBMPathGenerator gtor(market, kMaturity, /*num_steps=*/1);
    const mcp::EuropeanOption put(kStrike, mcp::OptionType::Put);
    const mcp::MonteCarloPricer pricer(
        default_config(kDefaultSeed, kDefaultPaths, mcp::VarianceReduction::ControlVariate));

    const double bs = mcp::option_price(market, kStrike, kMaturity, mcp::OptionType::Put);
    const mcp::MCResult mc = pricer.price(gtor, put);

    EXPECT_LT(std::abs(mc.price - bs), 4.0 * mc.std_error);
}

TEST(MonteCarloEuropean, ControlVariateCallStandardError)
{
    const auto market = default_market();
    const mcp::GBMPathGenerator gtor(market, kMaturity, /*num_steps=*/1);
    const mcp::EuropeanOption call(kStrike, mcp::OptionType::Call);
    const mcp::MonteCarloPricer pricer(
        default_config(kDefaultSeed, kDefaultPaths, mcp::VarianceReduction::ControlVariate));

    const mcp::MCResult mc = pricer.price(gtor, call);

    EXPECT_GE(mc.std_error, 0.00545);
    EXPECT_LE(mc.std_error, 0.00578);
}

TEST(MonteCarloEuropean, ControlVariatePutStandardError)
{
    const auto market = default_market();
    const mcp::GBMPathGenerator gtor(market, kMaturity, /*num_steps=*/1);
    const mcp::EuropeanOption put(kStrike, mcp::OptionType::Put);
    const mcp::MonteCarloPricer pricer(
        default_config(kDefaultSeed, kDefaultPaths, mcp::VarianceReduction::ControlVariate));

    const mcp::MCResult mc = pricer.price(gtor, put);

    EXPECT_GE(mc.std_error, 0.00543);
    EXPECT_LE(mc.std_error, 0.00577);
}

TEST(MonteCarloEuropean, ControlVariateVarianceReductionFactor)
{
    const auto market = default_market();
    const mcp::GBMPathGenerator gtor(market, kMaturity, /*num_steps=*/1);
    const mcp::EuropeanOption call(kStrike, mcp::OptionType::Call);
    const mcp::EuropeanOption put(kStrike, mcp::OptionType::Put);

    const mcp::MonteCarloPricer plain_pricer(
        default_config(kDefaultSeed, kDefaultPaths, mcp::VarianceReduction::None));
    const mcp::MonteCarloPricer cv_pricer(
        default_config(kDefaultSeed, kDefaultPaths, mcp::VarianceReduction::ControlVariate));

    const mcp::MCResult plain_call = plain_pricer.price(gtor, call);
    const mcp::MCResult cv_call = cv_pricer.price(gtor, call);
    const double call_se_ratio = plain_call.std_error / cv_call.std_error;
    const double call_vrf = call_se_ratio * call_se_ratio;

    EXPECT_GE(call_vrf, 6.0);
    EXPECT_LE(call_vrf, 8.0);

    const mcp::MCResult plain_put = plain_pricer.price(gtor, put);
    const mcp::MCResult cv_put = cv_pricer.price(gtor, put);
    const double put_se_ratio = plain_put.std_error / cv_put.std_error;
    const double put_vrf = put_se_ratio * put_se_ratio;

    EXPECT_GE(put_vrf, 2.0);
    EXPECT_LE(put_vrf, 2.8);
}

TEST(MonteCarloEuropean, ControlVariateBeta)
{
    const auto market = default_market();
    const mcp::GBMPathGenerator gtor(market, kMaturity, /*num_steps=*/1);
    const mcp::EuropeanOption call(kStrike, mcp::OptionType::Call);
    const mcp::EuropeanOption put(kStrike, mcp::OptionType::Put);
    const mcp::MonteCarloPricer pricer(
        default_config(kDefaultSeed, kDefaultPaths, mcp::VarianceReduction::ControlVariate));

    const mcp::MCResult mc_call = pricer.price(gtor, call);
    const mcp::MCResult mc_put = pricer.price(gtor, put);

    EXPECT_GE(mc_call.beta, 0.65);
    EXPECT_LE(mc_call.beta, 0.70);
    EXPECT_GE(mc_put.beta, -0.35);
    EXPECT_LE(mc_put.beta, -0.30);

    // Since (S_T - K) is linear in S_T, Cov(S_T - K, S_T) / Var(S_T) = 1.
    EXPECT_NEAR(mc_call.beta - mc_put.beta, 1.0, 1e-9);
}

TEST(MonteCarloEuropean, ControlVariatePutCallParityExact)
{
    // Parity holds identically (not merely within Monte Carlo error) because on every path,
    // max(S_T - K, 0) - max(K - S_T, 0) = S_T - K, which is linear in the control S_T.
    // The control variate adjustment therefore eliminates the sample-mean residual of S_T exactly.
    const auto market = default_market();
    const mcp::GBMPathGenerator gtor(market, kMaturity, /*num_steps=*/1);
    const mcp::EuropeanOption call(kStrike, mcp::OptionType::Call);
    const mcp::EuropeanOption put(kStrike, mcp::OptionType::Put);
    const mcp::MonteCarloPricer pricer(
        default_config(kDefaultSeed, kDefaultPaths, mcp::VarianceReduction::ControlVariate));

    const mcp::MCResult mc_call = pricer.price(gtor, call);
    const mcp::MCResult mc_put = pricer.price(gtor, put);

    const double expected_diff = kSpot * std::exp(-kDividend * kMaturity)
        - kStrike * std::exp(-kRate * kMaturity);
    EXPECT_NEAR(mc_call.price - mc_put.price, expected_diff, 1e-9);
}

TEST(MonteCarloEuropean, ControlVariateReportsSamplesAndBeta)
{
    const auto market = default_market();
    const mcp::GBMPathGenerator gtor(market, kMaturity, /*num_steps=*/1);
    const mcp::EuropeanOption call(kStrike, mcp::OptionType::Call);
    const mcp::MonteCarloPricer pricer(
        default_config(kDefaultSeed, kDefaultPaths, mcp::VarianceReduction::ControlVariate));

    const mcp::MCResult mc = pricer.price(gtor, call);

    EXPECT_EQ(mc.num_paths, kDefaultPaths);
    EXPECT_EQ(mc.num_samples, kDefaultPaths);
    EXPECT_NE(mc.beta, 0.0);
}

TEST(MonteCarloEuropean, ControlVariateCoverage)
{
    const double call_coverage = measure_coverage(mcp::OptionType::Call, mcp::VarianceReduction::ControlVariate);
    EXPECT_GE(call_coverage, 0.90);
    EXPECT_LE(call_coverage, 0.99);

    const double put_coverage = measure_coverage(mcp::OptionType::Put, mcp::VarianceReduction::ControlVariate);
    EXPECT_GE(put_coverage, 0.90);
    EXPECT_LE(put_coverage, 0.99);
}

TEST(MonteCarloEuropean, ControlVariateZeroVolatilityFallsBack)
{
    // Exercises the var_x() > 0.0 fallback branch when S_T is deterministic.
    const mcp::Market zero_vol_market { 100.0, 0.05, 0.0, 0.0 };
    const mcp::GBMPathGenerator gtor(zero_vol_market, kMaturity, /*num_steps=*/1);
    const mcp::EuropeanOption call(kStrike, mcp::OptionType::Call);
    const mcp::MonteCarloPricer pricer(
        default_config(kDefaultSeed, kDefaultPaths, mcp::VarianceReduction::ControlVariate));

    const double bs = mcp::option_price(zero_vol_market, kStrike, kMaturity, mcp::OptionType::Call);
    const mcp::MCResult mc = pricer.price(gtor, call);

    EXPECT_FALSE(std::isnan(mc.price));
    EXPECT_FALSE(std::isnan(mc.std_error));
    EXPECT_FALSE(std::isnan(mc.beta));
    EXPECT_EQ(mc.beta, 0.0);
    EXPECT_EQ(mc.std_error, 0.0);
    EXPECT_NEAR(mc.price, bs, 1e-12);
}

TEST(MonteCarloEuropean, ControlVariateSameSeedReproducible)
{
    const auto market = default_market();
    const mcp::GBMPathGenerator gtor(market, kMaturity, /*num_steps=*/1);
    const mcp::EuropeanOption call(kStrike, mcp::OptionType::Call);
    const mcp::MonteCarloPricer pricer(
        default_config(kDefaultSeed, kDefaultPaths, mcp::VarianceReduction::ControlVariate));

    const mcp::MCResult run1 = pricer.price(gtor, call);
    const mcp::MCResult run2 = pricer.price(gtor, call);

    EXPECT_EQ(run1.price, run2.price);
    EXPECT_EQ(run1.std_error, run2.std_error);
    EXPECT_EQ(run1.beta, run2.beta);
}
TEST(MonteCarloEuropean, BothCallMatchesBlackScholes)
{
    const auto market = default_market();
    const mcp::GBMPathGenerator gtor(market, kMaturity, /*num_steps=*/1);
    const mcp::EuropeanOption call(kStrike, mcp::OptionType::Call);
    const mcp::MonteCarloPricer pricer(
        default_config(kDefaultSeed, kDefaultPaths, mcp::VarianceReduction::Both));

    const double bs = mcp::option_price(market, kStrike, kMaturity, mcp::OptionType::Call);
    const mcp::MCResult mc = pricer.price(gtor, call);

    EXPECT_LT(std::abs(mc.price - bs), 4.0 * mc.std_error);
}

TEST(MonteCarloEuropean, BothPutMatchesBlackScholes)
{
    const auto market = default_market();
    const mcp::GBMPathGenerator gtor(market, kMaturity, /*num_steps=*/1);
    const mcp::EuropeanOption put(kStrike, mcp::OptionType::Put);
    const mcp::MonteCarloPricer pricer(
        default_config(kDefaultSeed, kDefaultPaths, mcp::VarianceReduction::Both));

    const double bs = mcp::option_price(market, kStrike, kMaturity, mcp::OptionType::Put);
    const mcp::MCResult mc = pricer.price(gtor, put);

    EXPECT_LT(std::abs(mc.price - bs), 4.0 * mc.std_error);
}

TEST(MonteCarloEuropean, BothStandardError)
{
    const auto market = default_market();
    const mcp::GBMPathGenerator gtor(market, kMaturity, /*num_steps=*/1);
    const mcp::EuropeanOption call(kStrike, mcp::OptionType::Call);
    const mcp::EuropeanOption put(kStrike, mcp::OptionType::Put);
    const mcp::MonteCarloPricer pricer(
        default_config(kDefaultSeed, kDefaultPaths, mcp::VarianceReduction::Both));

    constexpr double expected_se = 0.00275;

    const mcp::MCResult mc_call = pricer.price(gtor, call);
    EXPECT_NEAR(mc_call.std_error, expected_se, 0.05 * expected_se);

    const mcp::MCResult mc_put = pricer.price(gtor, put);
    EXPECT_NEAR(mc_put.std_error, expected_se, 0.05 * expected_se);
}

TEST(MonteCarloEuropean, BothBeatsEachMethodAlone)
{
    const auto market = default_market();
    const mcp::GBMPathGenerator gtor(market, kMaturity, /*num_steps=*/1);
    const mcp::EuropeanOption call(kStrike, mcp::OptionType::Call);
    const mcp::EuropeanOption put(kStrike, mcp::OptionType::Put);

    const mcp::MonteCarloPricer anti_pricer(
        default_config(kDefaultSeed, kDefaultPaths, mcp::VarianceReduction::Antithetic));
    const mcp::MonteCarloPricer cv_pricer(
        default_config(kDefaultSeed, kDefaultPaths, mcp::VarianceReduction::ControlVariate));
    const mcp::MonteCarloPricer both_pricer(
        default_config(kDefaultSeed, kDefaultPaths, mcp::VarianceReduction::Both));

    const mcp::MCResult anti_call = anti_pricer.price(gtor, call);
    const mcp::MCResult cv_call = cv_pricer.price(gtor, call);
    const mcp::MCResult both_call = both_pricer.price(gtor, call);
    EXPECT_LT(both_call.std_error, anti_call.std_error);
    EXPECT_LT(both_call.std_error, cv_call.std_error);

    const mcp::MCResult anti_put = anti_pricer.price(gtor, put);
    const mcp::MCResult cv_put = cv_pricer.price(gtor, put);
    const mcp::MCResult both_put = both_pricer.price(gtor, put);
    EXPECT_LT(both_put.std_error, anti_put.std_error);
    EXPECT_LT(both_put.std_error, cv_put.std_error);
}

TEST(MonteCarloEuropean, BothVarianceReductionFactor)
{
    const auto market = default_market();
    const mcp::GBMPathGenerator gtor(market, kMaturity, /*num_steps=*/1);
    const mcp::EuropeanOption call(kStrike, mcp::OptionType::Call);
    const mcp::EuropeanOption put(kStrike, mcp::OptionType::Put);

    const mcp::MonteCarloPricer plain_pricer(
        default_config(kDefaultSeed, kDefaultPaths, mcp::VarianceReduction::None));
    const mcp::MonteCarloPricer both_pricer(
        default_config(kDefaultSeed, kDefaultPaths, mcp::VarianceReduction::Both));

    const mcp::MCResult plain_call = plain_pricer.price(gtor, call);
    const mcp::MCResult both_call = both_pricer.price(gtor, call);
    const double call_se_ratio = plain_call.std_error / both_call.std_error;
    const double call_vrf = call_se_ratio * call_se_ratio;

    EXPECT_GE(call_vrf, 22.0);
    EXPECT_LE(call_vrf, 36.0);

    const mcp::MCResult plain_put = plain_pricer.price(gtor, put);
    const mcp::MCResult both_put = both_pricer.price(gtor, put);
    const double put_se_ratio = plain_put.std_error / both_put.std_error;
    const double put_vrf = put_se_ratio * put_se_ratio;

    EXPECT_GE(put_vrf, 7.5);
    EXPECT_LE(put_vrf, 12.5);
}

TEST(MonteCarloEuropean, BothPutCallParityExact)
{
    // Parity remains exact because pair-averaging preserves linearity:
    // 0.5 * ((C_+ - P_+) + (C_- - P_-)) = 0.5 * (S_T,+ + S_T,-) - K,
    // which is linear in the pair-averaged control variate.
    const auto market = default_market();
    const mcp::GBMPathGenerator gtor(market, kMaturity, /*num_steps=*/1);
    const mcp::EuropeanOption call(kStrike, mcp::OptionType::Call);
    const mcp::EuropeanOption put(kStrike, mcp::OptionType::Put);
    const mcp::MonteCarloPricer pricer(
        default_config(kDefaultSeed, kDefaultPaths, mcp::VarianceReduction::Both));

    const mcp::MCResult mc_call = pricer.price(gtor, call);
    const mcp::MCResult mc_put = pricer.price(gtor, put);

    const double expected_diff = kSpot * std::exp(-kDividend * kMaturity)
        - kStrike * std::exp(-kRate * kMaturity);
    EXPECT_NEAR(mc_call.price - mc_put.price, expected_diff, 1e-9);
}

TEST(MonteCarloEuropean, BothBeta)
{
    const auto market = default_market();
    const mcp::GBMPathGenerator gtor(market, kMaturity, /*num_steps=*/1);
    const mcp::EuropeanOption call(kStrike, mcp::OptionType::Call);
    const mcp::EuropeanOption put(kStrike, mcp::OptionType::Put);
    const mcp::MonteCarloPricer pricer(
        default_config(kDefaultSeed, kDefaultPaths, mcp::VarianceReduction::Both));

    const mcp::MCResult mc_call = pricer.price(gtor, call);
    const mcp::MCResult mc_put = pricer.price(gtor, put);

    EXPECT_NEAR(mc_call.beta - mc_put.beta, 1.0, 1e-9);
}

TEST(MonteCarloEuropean, BothReportsPairsAsSamples)
{
    const auto market = default_market();
    const mcp::GBMPathGenerator gtor(market, kMaturity, /*num_steps=*/1);
    const mcp::EuropeanOption call(kStrike, mcp::OptionType::Call);
    const mcp::MonteCarloPricer pricer(
        default_config(kDefaultSeed, kDefaultPaths, mcp::VarianceReduction::Both));

    const mcp::MCResult mc = pricer.price(gtor, call);

    EXPECT_EQ(mc.num_paths, kDefaultPaths);
    EXPECT_EQ(mc.num_samples, kDefaultPaths / 2);
    EXPECT_NE(mc.beta, 0.0);
}

TEST(MonteCarloEuropean, BothCoverage)
{
    const double call_coverage = measure_coverage(mcp::OptionType::Call, mcp::VarianceReduction::Both);
    EXPECT_GE(call_coverage, 0.90);
    EXPECT_LE(call_coverage, 0.99);

    const double put_coverage = measure_coverage(mcp::OptionType::Put, mcp::VarianceReduction::Both);
    EXPECT_GE(put_coverage, 0.90);
    EXPECT_LE(put_coverage, 0.99);
}

TEST(MonteCarloEuropean, BothSameSeedReproducible)
{
    const auto market = default_market();
    const mcp::GBMPathGenerator gtor(market, kMaturity, /*num_steps=*/1);
    const mcp::EuropeanOption call(kStrike, mcp::OptionType::Call);
    const mcp::MonteCarloPricer pricer(
        default_config(kDefaultSeed, kDefaultPaths, mcp::VarianceReduction::Both));

    const mcp::MCResult run1 = pricer.price(gtor, call);
    const mcp::MCResult run2 = pricer.price(gtor, call);

    EXPECT_EQ(run1.price, run2.price);
    EXPECT_EQ(run1.std_error, run2.std_error);
    EXPECT_EQ(run1.beta, run2.beta);
}

