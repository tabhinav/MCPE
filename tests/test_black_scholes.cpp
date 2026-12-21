#include "mcp/black_scholes.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

// Values from Hull, J. C. (2012). Options, Futures, and Other Derivatives (9th ed.). Pearson Education Limited.
TEST(BlackScholes, ReferenceValuesTextbook) {
    mcp::Market market_params(100.0, 0.05, 0.0, 0.20);
    double K = 100.0;
    double T = 1.0;

    double call_price = mcp::option_price(market_params, K, T, mcp::OptionType::Call);
    double put_price = mcp::option_price(market_params, K, T, mcp::OptionType::Put);

    EXPECT_NEAR(call_price, 10.4506, 1e-4);
    EXPECT_NEAR(put_price, 5.5735, 1e-4);
}

// Values from Hull, J. C. (2012). Options, Futures, and Other Derivatives (9th ed.). Pearson Education Limited.
TEST(BlackScholes, ReferenceValuesHull) {
    mcp::Market market_params(42.0, 0.10, 0.0, 0.20);
    double K = 40.0;
    double T = 0.5;

    double call_price = mcp::option_price(market_params, K, T, mcp::OptionType::Call);
    double put_price = mcp::option_price(market_params, K, T, mcp::OptionType::Put);

    EXPECT_NEAR(call_price, 4.7594, 1e-4);
    EXPECT_NEAR(put_price, 0.8086, 1e-4);
}

/*
 * Moneyness definitions:
 * - ITM (In the Money): Positive intrinsic value (Call: S > K, Put: S < K)
 * - OTM (Out of the Money): Zero intrinsic value; expires worthless if exercised immediately (Call: S < K, Put: S > K)
 * - ATM (At the Money): Strike equals current underlying price (S == K), zero intrinsic value
 */
TEST(BlackScholes, ExpiryReturnsIntrinsic) {
    mcp::Market market_params(100.0, 0.05, 0.0, 0.2);
    double T = 0.0;

    // ATM: K = 100
    EXPECT_NEAR(mcp::option_price(market_params, 100.0, T, mcp::OptionType::Call), 0.0, 1e-12);
    EXPECT_NEAR(mcp::option_price(market_params, 100.0, T, mcp::OptionType::Put), 0.0, 1e-12);

    // ITM Call / OTM Put: K = 90
    EXPECT_NEAR(mcp::option_price(market_params, 90.0, T, mcp::OptionType::Call), 10.0, 1e-12);
    EXPECT_NEAR(mcp::option_price(market_params, 90.0, T, mcp::OptionType::Put), 0.0, 1e-12);

    // OTM Call / ITM Put: K = 110
    EXPECT_NEAR(mcp::option_price(market_params, 110.0, T, mcp::OptionType::Call), 0.0, 1e-12);
    EXPECT_NEAR(mcp::option_price(market_params, 110.0, T, mcp::OptionType::Put), 10.0, 1e-12);
}

TEST(BlackScholes, ZeroVolReturnsDiscountedIntrinsic) {
    double S = 100.0;
    double r = 0.05;
    double q = 0.0;
    double sigma = 0.0;
    mcp::Market market_params(S, r, q, sigma);
    double T = 1.0;

    // ITM Call: K = 100 -> 100 * (1 - e^-0.05) = 4.877057549928594
    EXPECT_NEAR(mcp::option_price(market_params, 100.0, T, mcp::OptionType::Call), 4.877057549928594, 1e-12);
    EXPECT_NEAR(mcp::option_price(market_params, 100.0, T, mcp::OptionType::Put), 0.0, 1e-12);

    // ATM-Forward: K = 100 * e^0.05 -> both payoffs are 0
    double K_atmf = 100.0 * std::exp(0.05);
    EXPECT_NEAR(mcp::option_price(market_params, K_atmf, T, mcp::OptionType::Call), 0.0, 1e-12);
    EXPECT_NEAR(mcp::option_price(market_params, K_atmf, T, mcp::OptionType::Put), 0.0, 1e-12);

    // ITM Put: K = 110 -> 110 * e^-0.05 - 100 = 4.635236695078547
    EXPECT_NEAR(mcp::option_price(market_params, 110.0, T, mcp::OptionType::Call), 0.0, 1e-12);
    EXPECT_NEAR(mcp::option_price(market_params, 110.0, T, mcp::OptionType::Put), 4.635236695078547, 1e-12);
}

TEST(Market, InvalidInputsThrow) {
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    constexpr double inf = std::numeric_limits<double>::infinity();

    // Spot S <= 0, NaN, or Inf
    EXPECT_THROW(mcp::Market(0.0, 0.05, 0.0, 0.2), std::invalid_argument);
    EXPECT_THROW(mcp::Market(-100.0, 0.05, 0.0, 0.2), std::invalid_argument);
    EXPECT_THROW(mcp::Market(nan, 0.05, 0.0, 0.2), std::invalid_argument);
    EXPECT_THROW(mcp::Market(inf, 0.05, 0.0, 0.2), std::invalid_argument);
    EXPECT_THROW(mcp::Market(-inf, 0.05, 0.0, 0.2), std::invalid_argument);

    // Risk-free rate r: NaN or Inf (negative rates are valid)
    EXPECT_THROW(mcp::Market(100.0, nan, 0.0, 0.2), std::invalid_argument);
    EXPECT_THROW(mcp::Market(100.0, inf, 0.0, 0.2), std::invalid_argument);
    EXPECT_THROW(mcp::Market(100.0, -inf, 0.0, 0.2), std::invalid_argument);

    // Dividend yield q: NaN or Inf (negative yields are valid)
    EXPECT_THROW(mcp::Market(100.0, 0.05, nan, 0.2), std::invalid_argument);
    EXPECT_THROW(mcp::Market(100.0, 0.05, inf, 0.2), std::invalid_argument);
    EXPECT_THROW(mcp::Market(100.0, 0.05, -inf, 0.2), std::invalid_argument);

    // Volatility sigma < 0, NaN, or Inf (sigma == 0.0 is valid)
    EXPECT_THROW(mcp::Market(100.0, 0.05, 0.0, -0.2), std::invalid_argument);
    EXPECT_THROW(mcp::Market(100.0, 0.05, 0.0, nan), std::invalid_argument);
    EXPECT_THROW(mcp::Market(100.0, 0.05, 0.0, inf), std::invalid_argument);
    EXPECT_THROW(mcp::Market(100.0, 0.05, 0.0, -inf), std::invalid_argument);
}

TEST(BlackScholes, InvalidInputsThrow) {
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    constexpr double inf = std::numeric_limits<double>::infinity();
    mcp::Market valid_market(100.0, 0.05, 0.0, 0.2);

    // Strike K <= 0, NaN, or Inf
    EXPECT_THROW((void)mcp::option_price(valid_market, 0.0, 1.0, mcp::OptionType::Call), std::invalid_argument);
    EXPECT_THROW((void)mcp::option_price(valid_market, -100.0, 1.0, mcp::OptionType::Put), std::invalid_argument);
    EXPECT_THROW((void)mcp::option_price(valid_market, nan, 1.0, mcp::OptionType::Call), std::invalid_argument);
    EXPECT_THROW((void)mcp::option_price(valid_market, inf, 1.0, mcp::OptionType::Call), std::invalid_argument);
    EXPECT_THROW((void)mcp::option_price(valid_market, -inf, 1.0, mcp::OptionType::Call), std::invalid_argument);

    // Maturity T < 0, NaN, or Inf (T == 0.0 is valid)
    EXPECT_THROW((void)mcp::option_price(valid_market, 100.0, -1.0, mcp::OptionType::Call), std::invalid_argument);
    EXPECT_THROW((void)mcp::option_price(valid_market, 100.0, nan, mcp::OptionType::Put), std::invalid_argument);
    EXPECT_THROW((void)mcp::option_price(valid_market, 100.0, inf, mcp::OptionType::Put), std::invalid_argument);
    EXPECT_THROW((void)mcp::option_price(valid_market, 100.0, -inf, mcp::OptionType::Put), std::invalid_argument);
}

TEST(Market, ValidEdgeInputsDontThrow) {
    EXPECT_NO_THROW(mcp::Market(1e-10, 0.05, 0.0, 0.0));   // Very small positive spot price and zero volatility
    EXPECT_NO_THROW(mcp::Market(100.0, -0.05, 0.0, 0.2));  // Negative interest rate
    EXPECT_NO_THROW(mcp::Market(100.0, 0.05, -0.02, 0.2)); // Negative dividend yield
}

TEST(BlackScholes, ValidEdgeInputsDontThrow) {
    mcp::Market valid_market(100.0, 0.05, 0.0, 0.2);

    // Very small positive strike price: K = 1e-10 -> Call ≈ S0 - K * e^(-rT) ≈ 100.0
    double call_small_k = std::numeric_limits<double>::quiet_NaN();
    EXPECT_NO_THROW(call_small_k = mcp::option_price(valid_market, 1e-10, 1.0, mcp::OptionType::Call));
    EXPECT_TRUE(std::isfinite(call_small_k));
    EXPECT_NEAR(call_small_k, 100.0 - 1e-10 * std::exp(-0.05), 1e-12);
    EXPECT_NEAR(call_small_k, 100.0, 1e-9);

    // Zero time to maturity: T = 0.0 with S0 = K = 100 -> Put must be as close to zero as possible (not NaN)
    double put_at_expiry = std::numeric_limits<double>::quiet_NaN();
    EXPECT_NO_THROW(put_at_expiry = mcp::option_price(valid_market, 100.0, 0.0, mcp::OptionType::Put));
    EXPECT_TRUE(std::isfinite(put_at_expiry));
    EXPECT_NEAR(put_at_expiry, 0.0, 1e-12);
}

TEST(BlackScholes, PutCallParitySelectedCases) {
    struct Case {
        const char* label;
        double S0, r, q, sigma, K, T;
    };

    const Case cases[] = {
        {"Standard ATM",          100.0,   0.05,  0.00, 0.20,   100.0, 1.0},
        {"ITM Call + div yield",  100.0,   0.05,  0.02, 0.25,    80.0, 0.5},
        {"Deep OTM Call",         100.0,   0.05,  0.02, 0.25,   200.0, 2.0},
        {"Large scale",         10000.0,   0.08,  0.03, 0.30, 12000.0, 1.5},
        {"Negative r and q",      100.0,  -0.02, -0.01, 0.20,   105.0, 1.0},
        {"Zero volatility",       100.0,   0.05,  0.01, 0.00,   110.0, 1.0},
        {"At expiration",         100.0,   0.05,  0.01, 0.20,    95.0, 0.0},
    };

    for (const auto& c : cases) {
        SCOPED_TRACE(::testing::Message() << c.label
                                          << " (S0=" << c.S0
                                          << ", r=" << c.r
                                          << ", q=" << c.q
                                          << ", sigma=" << c.sigma
                                          << ", K=" << c.K
                                          << ", T=" << c.T << ")");

        mcp::Market market(c.S0, c.r, c.q, c.sigma);
        const double call_price = mcp::option_price(market, c.K, c.T, mcp::OptionType::Call);
        const double put_price = mcp::option_price(market, c.K, c.T, mcp::OptionType::Put);

        const double discounted_S = c.S0 * std::exp(-c.q * c.T);
        const double discounted_K = c.K * std::exp(-c.r * c.T);
        const double parity_residual = (call_price - put_price) - (discounted_S - discounted_K);

        const double scale = std::max({discounted_S, discounted_K, call_price, put_price});
        const double tol = 64.0 * std::numeric_limits<double>::epsilon() * scale;

        EXPECT_NEAR(parity_residual, 0.0, tol);
    }
}

TEST(BlackScholes, PutCallParityGrid) {
    constexpr double S0 = 100.0;
    constexpr double r = 0.05;
    constexpr double q = 0.02;

    const double strikes[] = {50.0, 80.0, 100.0, 120.0, 200.0, 10000.0};
    const double vols[] = {0.0, 0.10, 0.25, 0.60};
    const double maturities[] = {0.0, 0.25, 1.0, 2.5};

    for (double K : strikes) {
        for (double sigma : vols) {
            mcp::Market market(S0, r, q, sigma);
            for (double T : maturities) {
                SCOPED_TRACE(::testing::Message() << "K=" << K << ", sigma=" << sigma << ", T=" << T);

                const double call_price = mcp::option_price(market, K, T, mcp::OptionType::Call);
                const double put_price = mcp::option_price(market, K, T, mcp::OptionType::Put);

                const double discounted_S = S0 * std::exp(-q * T);
                const double discounted_K = K * std::exp(-r * T);
                const double parity_residual = (call_price - put_price) - (discounted_S - discounted_K);

                const double scale = std::max({discounted_S, discounted_K, call_price, put_price});
                const double tol = 64.0 * std::numeric_limits<double>::epsilon() * scale;

                EXPECT_NEAR(parity_residual, 0.0, tol);
            }
        }
    }
}
