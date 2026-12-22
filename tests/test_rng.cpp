#include "mcp/rng.hpp"
#include "mcp/stats.hpp"

#include <gtest/gtest.h>

#include <cstddef>
#include <span>
#include <vector>

// two identical sources with the same seed and stream_id
// should produce the same sequence of random numbers
TEST(NormalSourceTest, SameSeedProducesSameSequence)
{

    mcp::NormalSource source1(12345, 67890);
    mcp::NormalSource source2(12345, 67890);

    std::vector<double> output1(1000);
    std::vector<double> output2(1000);
    source1.fill(output1);
    source2.fill(output2);

    for (int j = 0; j < 1000; ++j) {
        // check that the two outputs are equal
        EXPECT_EQ(output1[j], output2[j]);
    }
}
TEST(NormalSourceTest, DifferentMasterSeedProducesDifferentSequence)
{

    // Case 1: Different master_seed, same stream_id
    mcp::NormalSource source1(12345, 67890);
    mcp::NormalSource source2(54321, 67890);

    std::vector<double> output1(1000);
    std::vector<double> output2(1000);
    source1.fill(output1);
    source2.fill(output2);
    for (int i = 0; i < 1000; ++i) {
        // check that the two outputs are not equal
        EXPECT_NE(output1[i], output2[i]);
    }
}
TEST(NormalSourceTest, DifferentStreamIdProducesDifferentSequence)
{

    // Case 2: Same master_seed, different stream_id
    mcp::NormalSource source1(12345, 67890);
    mcp::NormalSource source2(12345, 98765);

    std::vector<double> output1(1000);
    std::vector<double> output2(1000);
    source1.fill(output1);
    source2.fill(output2);
    for (int i = 0; i < 1000; ++i) {
        // check that the two outputs are not equal
        EXPECT_NE(output1[i], output2[i]);
    }
}
TEST(NormalSourceTest, DifferentMasterSeedAndStreamIdProducesDifferentSequence)
{

    // Case 3: Different master_seed and different stream_id
    mcp::NormalSource source1(12345, 67890);
    mcp::NormalSource source2(54321, 98765);

    std::vector<double> output1(1000);
    std::vector<double> output2(1000);
    source1.fill(output1);
    source2.fill(output2);
    for (int i = 0; i < 1000; ++i) {
        // check that the two outputs are not equal
        EXPECT_NE(output1[i], output2[i]);
    }
}

// Same low 32 bits and different high 32 bits of master_seed with same stream_id should produce different sequences
TEST(NormalSourceTest, HighBitSplit)
{

    mcp::NormalSource source1(0x00000000FFFFFFFF, 67890);
    mcp::NormalSource source2(0xFFFFFFFFFFFFFFFF, 67890);

    std::vector<double> output1(1000);
    std::vector<double> output2(1000);
    source1.fill(output1);
    source2.fill(output2);

    for (int i = 0; i < 1000; ++i) {
        // check that the two outputs are not equal
        EXPECT_NE(output1[i], output2[i]);
    }
}

// source1: one fill of 1000
// source2: two fills of 500
TEST(NormalSourceTest, FillContinuesSequence)
{
    mcp::NormalSource source1(12345, 67890);
    mcp::NormalSource source2(12345, 67890);

    std::vector<double> output1(1000);
    std::vector<double> output2(1000);

    source1.fill(output1);

    auto out2_span = std::span(output2);
    source2.fill(out2_span.first(500));
    source2.fill(out2_span.last(500));

    for (std::size_t i = 0; i < 1000; ++i) {
        EXPECT_EQ(output1[i], output2[i]);
    }
}
TEST(NormalSourceTest, MomentsAreStandardNormal)
{
    mcp::NormalSource source(12345, 67890);

    std::vector<double> output(1000000);
    source.fill(output);

    mcp::RunningStats stats;
    for (const auto& val : output) {
        stats.update(val);
    }

    // N = 1e6 draws: SE of mean = 1/sqrt(N) = 0.001, SE of sample variance = sqrt(2/N) ≈ 0.0014.
    // Tolerances are ~4 SE.    EXPECT_NEAR(stats.mean(), 0.0, 0.004);
    EXPECT_NEAR(stats.variance(), 1.0, 0.006);
}
TEST(NormalSourceTest, MovePreservesState)
{
    mcp::NormalSource source1(12345, 67890);
    std::vector<double> output1(1000);
    source1.fill(output1);

    // Move source1 to source2
    mcp::NormalSource source2(std::move(source1));

    std::vector<double> output2(1000);
    source2.fill(output2);

    // create source 3 with output3
    mcp::NormalSource source3(12345, 67890);
    std::vector<double> output3(2000);
    source3.fill(output3);

    for (std::size_t i = 0; i < 1000; ++i) {
        // compare output1 to output3's first 1000 and output2 to output3's next 1000
        EXPECT_EQ(output1[i], output3[i]);
        EXPECT_EQ(output2[i], output3[i + 1000]);
    }
}