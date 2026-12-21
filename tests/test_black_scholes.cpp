#include <gtest/gtest.h>
#include "mcp/black_scholes.hpp"

// Values from Book Hull, J. C. (2012). Options, Futures, and Other Derivatives (9th ed.). Pearson Education Limited.
TEST(BlackScholes, ReferenceValuesTextbook) {
    mcp::Market market_params(100.0, 0.05, 0.0, 0.20);
    double K = 100.0;
    double T = 1.0;

    double call_price = mcp::option_price(market_params, K, T, mcp::OptionType::Call);
    double put_price = mcp::option_price(market_params, K, T, mcp::OptionType::Put);

    EXPECT_NEAR(call_price, 10.4506, 1e-4);
    EXPECT_NEAR(put_price, 5.5735, 1e-4);
}

// Values from Book Hull, J. C. (2012). Options, Futures, and Other Derivatives (9th ed.). Pearson Education Limited.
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
 ITM (In the Money) - The option has positive intrinsic value
    Call: S > K
    Put: S < K
 OTM (Out of the Money) - The option has zero intrinsic value and would expire worthless if exercised immediately
    Call: S < K
    Put: S > K
 ATM (At the Money) - The strike price is equal (or nearly equal) to the current underlying price (S ≈ K), giving it zero intrinsic value.
    Call: S = K
    Put: S = K
*/

TEST(BlackScholes, ExpiryReturnsIntrinsic) {
    mcp::Market market_params(100.0, 0.05, 0.0, 0.2);
    double T = 0.0;

    // ATM : K = 100
    EXPECT_NEAR(mcp::option_price(market_params, 100.0, T, mcp::OptionType::Call), 0.0, 1e-12);
    EXPECT_NEAR(mcp::option_price(market_params, 100.0, T, mcp::OptionType::Put), 0.0, 1e-12);

    // ITM Call / OTM Put : K = 90
    EXPECT_NEAR(mcp::option_price(market_params, 90.0, T, mcp::OptionType::Call), 10.0, 1e-12);
    EXPECT_NEAR(mcp::option_price(market_params, 90.0, T, mcp::OptionType::Put), 0.0, 1e-12);

    // OTM Call / ITM Put : K = 110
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
