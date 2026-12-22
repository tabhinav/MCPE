#include "mcp/payoff.hpp"

#include <gtest/gtest.h>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {

TEST(EuropeanOptionTest, ExactPayoffs) {
    const mcp::EuropeanOption call(100.0, mcp::OptionType::Call);
    const mcp::EuropeanOption put(100.0, mcp::OptionType::Put);

    const std::vector<double> path1{90.0, 110.0};
    EXPECT_EQ(call(path1), 10.0);
    EXPECT_EQ(put(path1), 0.0);

    const std::vector<double> path2{110.0, 90.0};
    EXPECT_EQ(call(path2), 0.0);
    EXPECT_EQ(put(path2), 10.0);

    const std::vector<double> path3{100.0};
    EXPECT_EQ(call(path3), 0.0);
    EXPECT_EQ(put(path3), 0.0);

    // Only the last price counts for European payoffs
    const std::vector<double> path4{50.0, 150.0, 100.0};
    EXPECT_EQ(call(path4), 0.0);
    EXPECT_EQ(put(path4), 0.0);
}

TEST(EuropeanOptionTest, InvalidStrikeThrows) {
    EXPECT_THROW(mcp::EuropeanOption(0.0, mcp::OptionType::Call), std::invalid_argument);
    EXPECT_THROW(mcp::EuropeanOption(-5.0, mcp::OptionType::Put), std::invalid_argument);

    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    EXPECT_THROW(mcp::EuropeanOption(nan, mcp::OptionType::Call), std::invalid_argument);
    EXPECT_THROW(mcp::EuropeanOption(inf, mcp::OptionType::Call), std::invalid_argument);
    EXPECT_THROW(mcp::EuropeanOption(-inf, mcp::OptionType::Put), std::invalid_argument);
}

TEST(EuropeanOptionTest, EmptyPathThrows) {
    const mcp::EuropeanOption call(100.0, mcp::OptionType::Call);
    const std::vector<double> empty_path{};

    EXPECT_THROW((void)call(empty_path), std::invalid_argument);
}

TEST(EuropeanOptionTest, PolymorphicPayoffReferenceReturnsExpectedPayoffs) {
    const mcp::EuropeanOption call(100.0, mcp::OptionType::Call);
    const mcp::EuropeanOption put(100.0, mcp::OptionType::Put);

    const mcp::Payoff& call_ref = call;
    const mcp::Payoff& put_ref = put;

    const std::vector<double> path_up{90.0, 110.0};
    EXPECT_EQ(call_ref(path_up), 10.0);
    EXPECT_EQ(put_ref(path_up), 0.0);

    const std::vector<double> path_down{110.0, 90.0};
    EXPECT_EQ(call_ref(path_down), 0.0);
    EXPECT_EQ(put_ref(path_down), 10.0);
}

} // namespace
