#include "mcp/stats.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <cstddef>
#include <utility>
#include <vector>

namespace {

// Helper function to create a RunningStats object from a vector of values.
mcp::RunningStats from_values(const std::vector<double>& values)
{
    mcp::RunningStats stats;
    for (double x : values) {
        stats.update(x);
    }
    return stats;
}

// Helper function to create a RunningCovariance object from a vector of pairs.
mcp::RunningCovariance from_pairs(const std::vector<std::pair<double, double>>& pairs)
{
    mcp::RunningCovariance cov;
    for (const auto& [x, y] : pairs) {
        cov.update(x, y);
    }
    return cov;
}

} // namespace

TEST(RunningStatsTest, KnownSmallDataset)
{
    const auto stats = from_values({ 2.0, 4.0, 4.0, 4.0, 5.0, 5.0, 7.0, 9.0 });

    EXPECT_EQ(stats.count(), std::size_t { 8 });
    EXPECT_NEAR(stats.mean(), 5.0, 1e-12);
    EXPECT_NEAR(stats.variance(), 32.0 / 7.0, 1e-12);
}

TEST(RunningStatsTest, LargeOffsetNoCancellation)
{
    const double offset = 1e9;
    const std::vector<double> values = { offset + 4.0, offset + 7.0, offset + 13.0, offset + 16.0 };
    const auto stats = from_values(values);

    EXPECT_EQ(stats.count(), std::size_t { 4 });
    EXPECT_NEAR(stats.mean(), offset + 10.0, 1e-6);
    EXPECT_NEAR(stats.variance(), 30.0, 1e-6);

    // Verify the naive one-pass formula suffers catastrophic cancellation on the same data.
    double sum = 0.0;
    double sum_sq = 0.0;
    for (double x : values) {
        sum += x;
        sum_sq += x * x;
    }
    const double n = static_cast<double>(values.size());
    const double naive_variance = (sum_sq - (sum * sum) / n) / (n - 1.0);
    EXPECT_GT(std::abs(naive_variance - 30.0), 1.0);
}

TEST(RunningStatsTest, MergeMatchesSingleStream)
{
    const std::vector<double> part1 = { 2.0, 4.0, 4.0 };
    const std::vector<double> part2 = { 4.0, 5.0, 5.0, 7.0, 9.0 };

    auto merged = from_values(part1);
    const auto right = from_values(part2);
    merged.merge(right);

    const auto single = from_values({ 2.0, 4.0, 4.0, 4.0, 5.0, 5.0, 7.0, 9.0 });

    EXPECT_EQ(merged.count(), single.count());
    EXPECT_NEAR(merged.mean(), single.mean(), 1e-12);
    EXPECT_NEAR(merged.variance(), single.variance(), 1e-12);
}

TEST(RunningStatsTest, MergeWithEmpty)
{
    const std::vector<double> values = { 2.0, 4.0, 4.0, 4.0, 5.0, 5.0, 7.0, 9.0 };
    const auto expected = from_values(values);

    // Empty merged into full
    auto target_full = from_values(values);
    const mcp::RunningStats empty_source;
    target_full.merge(empty_source);

    EXPECT_EQ(target_full.count(), expected.count());
    EXPECT_EQ(target_full.mean(), expected.mean());
    EXPECT_EQ(target_full.variance(), expected.variance());

    // Full merged into empty
    mcp::RunningStats target_empty;
    target_empty.merge(expected);

    EXPECT_EQ(target_empty.count(), expected.count());
    EXPECT_EQ(target_empty.mean(), expected.mean());
    EXPECT_EQ(target_empty.variance(), expected.variance());
}

TEST(RunningStatsTest, ManyBlocksMergeMatchesSingleStream)
{
    constexpr std::size_t kNumBlocks = 10;
    constexpr std::size_t kBlockSize = 10'000;
    constexpr std::size_t kTotalCount = kNumBlocks * kBlockSize;

    mcp::RunningStats single_stream;
    for (std::size_t i = 0; i < kTotalCount; ++i) {
        const double val = 100.0 + 10.0 * std::sin(static_cast<double>(i));
        single_stream.update(val);
    }

    mcp::RunningStats merged_blocks;
    for (std::size_t block = 0; block < kNumBlocks; ++block) {
        mcp::RunningStats block_stats;
        const std::size_t start = block * kBlockSize;
        for (std::size_t j = 0; j < kBlockSize; ++j) {
            const double val = 100.0 + 10.0 * std::sin(static_cast<double>(start + j));
            block_stats.update(val);
        }
        merged_blocks.merge(block_stats);
    }

    EXPECT_EQ(merged_blocks.count(), single_stream.count());
    EXPECT_NEAR(merged_blocks.mean(), single_stream.mean(),
        1e-12 * std::abs(single_stream.mean()));
    EXPECT_NEAR(merged_blocks.variance(), single_stream.variance(),
        1e-12 * std::abs(single_stream.variance()));
}

TEST(RunningStatsTest, UndefinedVarianceIsNaN)
{
    const mcp::RunningStats empty;
    EXPECT_EQ(empty.count(), std::size_t { 0 });
    EXPECT_TRUE(std::isnan(empty.variance()));
    EXPECT_TRUE(std::isnan(empty.population_variance()));

    mcp::RunningStats single;
    single.update(42.0);
    EXPECT_EQ(single.count(), std::size_t { 1 });
    EXPECT_TRUE(std::isnan(single.variance()));
    EXPECT_DOUBLE_EQ(single.population_variance(), 0.0);
}

TEST(RunningStatsTest, ResetFunctionality)
{
    mcp::RunningStats stats;
    stats.update(10.0);
    stats.update(20.0);
    stats.reset();
    EXPECT_EQ(stats.count(), std::size_t { 0 });
    EXPECT_DOUBLE_EQ(stats.mean(), 0.0);
    EXPECT_TRUE(std::isnan(stats.variance()));

    stats.update(30.0);
    EXPECT_EQ(stats.count(), std::size_t { 1 });
    EXPECT_DOUBLE_EQ(stats.mean(), 30.0);
    EXPECT_TRUE(std::isnan(stats.variance()));
}

TEST(RunningCovarianceTest, KnownSmallDataset)
{
    const auto cov = from_pairs({ { 1.0, 2.0 }, { 2.0, 4.0 }, { 3.0, 6.0 }, { 4.0, 8.0 } });

    EXPECT_EQ(cov.count(), std::size_t { 4 });
    EXPECT_NEAR(cov.mean_x(), 2.5, 1e-12);
    EXPECT_NEAR(cov.mean_y(), 5.0, 1e-12);
    EXPECT_NEAR(cov.var_x(), 5.0 / 3.0, 1e-12);
    EXPECT_NEAR(cov.var_y(), 20.0 / 3.0, 1e-12);
    EXPECT_NEAR(cov.covariance(), 10.0 / 3.0, 1e-12);
}

TEST(RunningCovarianceTest, NegativeCovariance)
{
    const auto cov = from_pairs({ { 1.0, -1.0 }, { 2.0, -2.0 }, { 3.0, -3.0 }, { 4.0, -4.0 } });

    EXPECT_NEAR(cov.var_x(), 5.0 / 3.0, 1e-12);
    EXPECT_NEAR(cov.covariance(), -cov.var_x(), 1e-12);
    EXPECT_NEAR(cov.covariance(), -5.0 / 3.0, 1e-12);
}

TEST(RunningCovarianceTest, UncorrelatedDataGivesZeroCovariance)
{
    const auto cov = from_pairs({ { 1.0, 1.0 }, { -1.0, 1.0 }, { 1.0, -1.0 }, { -1.0, -1.0 } });

    EXPECT_NEAR(cov.covariance(), 0.0, 1e-12);
}

TEST(RunningCovarianceTest, LargeOffsetNoCancellation)
{
    constexpr double offset = 1e9;
    const auto cov = from_pairs({
        { offset + 1.0, offset + 2.0 },
        { offset + 2.0, offset + 4.0 },
        { offset + 3.0, offset + 6.0 },
        { offset + 4.0, offset + 8.0 },
    });

    EXPECT_NEAR(cov.var_x(), 5.0 / 3.0, 1e-6);
    EXPECT_NEAR(cov.covariance(), 10.0 / 3.0, 1e-6);
}

TEST(RunningCovarianceTest, MergeMatchesSingleStream)
{
    auto merged = from_pairs({ { 1.0, 2.0 }, { 2.0, 4.0 } });
    const auto right = from_pairs({ { 3.0, 6.0 }, { 4.0, 8.0 } });
    merged.merge(right);

    const auto single = from_pairs({ { 1.0, 2.0 }, { 2.0, 4.0 }, { 3.0, 6.0 }, { 4.0, 8.0 } });

    EXPECT_EQ(merged.count(), single.count());
    EXPECT_NEAR(merged.mean_x(), single.mean_x(), 1e-12);
    EXPECT_NEAR(merged.mean_y(), single.mean_y(), 1e-12);
    EXPECT_NEAR(merged.var_x(), single.var_x(), 1e-12);
    EXPECT_NEAR(merged.var_y(), single.var_y(), 1e-12);
    EXPECT_NEAR(merged.covariance(), single.covariance(), 1e-12);
}

TEST(RunningCovarianceTest, ManyBlocksMergeMatchesSingleStream)
{
    constexpr std::size_t kNumBlocks = 10;
    constexpr std::size_t kBlockSize = 10'000;
    constexpr std::size_t kTotalCount = kNumBlocks * kBlockSize;

    mcp::RunningCovariance single_stream;
    for (std::size_t i = 0; i < kTotalCount; ++i) {
        const double di = static_cast<double>(i);
        const double x = 100.0 + 10.0 * std::sin(di);
        const double y = 50.0 + 5.0 * std::cos(di) + 0.5 * x;
        single_stream.update(x, y);
    }

    mcp::RunningCovariance merged_blocks;
    for (std::size_t block = 0; block < kNumBlocks; ++block) {
        mcp::RunningCovariance block_cov;
        const std::size_t start = block * kBlockSize;
        for (std::size_t j = 0; j < kBlockSize; ++j) {
            const double di = static_cast<double>(start + j);
            const double x = 100.0 + 10.0 * std::sin(di);
            const double y = 50.0 + 5.0 * std::cos(di) + 0.5 * x;
            block_cov.update(x, y);
        }
        merged_blocks.merge(block_cov);
    }

    EXPECT_EQ(merged_blocks.count(), single_stream.count());
    EXPECT_NEAR(merged_blocks.var_x(), single_stream.var_x(),
        1e-12 * std::abs(single_stream.var_x()));
    EXPECT_NEAR(merged_blocks.covariance(), single_stream.covariance(),
        1e-12 * std::abs(single_stream.covariance()));
}

TEST(RunningCovarianceTest, MergeWithEmpty)
{
    const auto expected = from_pairs({ { 1.0, 2.0 }, { 2.0, 4.0 }, { 3.0, 6.0 }, { 4.0, 8.0 } });

    // Empty merged into full
    auto target_full = expected;
    const mcp::RunningCovariance empty_source;
    target_full.merge(empty_source);

    EXPECT_EQ(target_full.count(), expected.count());
    EXPECT_EQ(target_full.mean_x(), expected.mean_x());
    EXPECT_EQ(target_full.mean_y(), expected.mean_y());
    EXPECT_EQ(target_full.var_x(), expected.var_x());
    EXPECT_EQ(target_full.var_y(), expected.var_y());
    EXPECT_EQ(target_full.covariance(), expected.covariance());

    // Full merged into empty
    mcp::RunningCovariance target_empty;
    target_empty.merge(expected);

    EXPECT_EQ(target_empty.count(), expected.count());
    EXPECT_EQ(target_empty.mean_x(), expected.mean_x());
    EXPECT_EQ(target_empty.mean_y(), expected.mean_y());
    EXPECT_EQ(target_empty.var_x(), expected.var_x());
    EXPECT_EQ(target_empty.var_y(), expected.var_y());
    EXPECT_EQ(target_empty.covariance(), expected.covariance());
}

TEST(RunningCovarianceTest, UndefinedStatisticsAreNaN)
{
    const mcp::RunningCovariance empty;
    EXPECT_EQ(empty.count(), std::size_t { 0 });
    EXPECT_TRUE(std::isnan(empty.var_x()));
    EXPECT_TRUE(std::isnan(empty.var_y()));
    EXPECT_TRUE(std::isnan(empty.covariance()));

    mcp::RunningCovariance single;
    single.update(1.0, 2.0);
    EXPECT_EQ(single.count(), std::size_t { 1 });
    EXPECT_TRUE(std::isnan(single.var_x()));
    EXPECT_TRUE(std::isnan(single.var_y()));
    EXPECT_TRUE(std::isnan(single.covariance()));
}

TEST(RunningCovarianceTest, ResetFunctionality)
{
    mcp::RunningCovariance cov;
    cov.update(1.0, 2.0);
    cov.update(2.0, 4.0);
    cov.update(3.0, 6.0);

    cov.reset();
    EXPECT_EQ(cov.count(), std::size_t { 0 });
    EXPECT_TRUE(std::isnan(cov.covariance()));

    cov.update(7.0, 11.0);
    EXPECT_EQ(cov.count(), std::size_t { 1 });
    EXPECT_DOUBLE_EQ(cov.mean_x(), 7.0);
    EXPECT_DOUBLE_EQ(cov.mean_y(), 11.0);
}
