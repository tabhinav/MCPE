#include <gtest/gtest.h>
#include "mcp/black_scholes.hpp"

TEST(BlackScholes, ReferenceValuesTextbook) {
    mcp::Market market_params(100.0, 0.05, 0.0, 0.20);
    double K = 100.0;
    double T = 1.0;

    double call_price = mcp::option_price(market_params, K, T, mcp::OptionType::Call);
    double put_price = mcp::option_price(market_params, K, T, mcp::OptionType::Put);

    EXPECT_NEAR(call_price, 10.4506, 1e-4);
    EXPECT_NEAR(put_price, 5.5735, 1e-4);
}

TEST(BlackScholes, ReferenceValuesHull) {
    mcp::Market market_params(42.0, 0.10, 0.0, 0.20);
    double K = 40.0;
    double T = 0.5;

    double call_price = mcp::option_price(market_params, K, T, mcp::OptionType::Call);
    double put_price = mcp::option_price(market_params, K, T, mcp::OptionType::Put);

    EXPECT_NEAR(call_price, 4.7594, 1e-4);
    EXPECT_NEAR(put_price, 0.8086, 1e-4);
}

TEST(BlackScholes, ExpiryReturnsIntrinsic) {
    mcp::Market market_params(100.0, 0.05, 0.0, 0.2);
    double K = 100.0;
    double T = 0.0;

    double call_price = mcp::option_price(market_params, K, T, mcp::OptionType::Call);
    double put_price = mcp::option_price(market_params, K, T, mcp::OptionType::Put);

    EXPECT_NEAR(call_price, 0.0, 1e-12);
    EXPECT_NEAR(put_price, 0.0, 1e-12);
}

TEST(BlackScholes, ZeroVolReturnsDiscountedIntrinsic) {
    double S = 100.0;
    double r = 0.05;
    double q = 0.0;
    double sigma = 0.0;
    mcp::Market market_params(S, r, q, sigma);

    double K = 100.0;
    double T = 1.0;

    double call_price = mcp::option_price(market_params, K, T, mcp::OptionType::Call);
    double put_price = mcp::option_price(market_params, K, T, mcp::OptionType::Put);

    // Independent hand-calculated benchmark: 100 * (1 - e^-0.05) = 4.877057549928594
    EXPECT_NEAR(call_price, 4.877057549928594, 1e-12);
    EXPECT_NEAR(put_price, 0.0, 1e-12);
}
