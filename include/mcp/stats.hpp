#pragma once

#include <cstddef>

namespace mcp {
    // Running count, mean, and M2 of a stream of values.
    // Updates use Welford's algorithm and merging uses Chan's formula.
    class RunningStats {
    private:
        std::size_t count_ = 0;
        double mean_ = 0.0;
        double m2_ = 0.0;

    public:
        RunningStats() = default;

        // Welford's update: adds one value in O(1) without storing the data.
        // Avoids the naive sum-of-squares formula, var = (sum(x^2) - sum(x)^2/n) / (n - 1),
        // which subtracts two large, nearly equal numbers when the mean is much larger
        // than the spread, and so loses most of its significant digits.
        void update(double value);

        // Chan's formula: combines the summaries (count, mean, M2) of two independent
        // batches in O(1), without the raw data. This lets each block of paths keep its
        // own RunningStats and have them combined afterwards (used for multithreading in M5).
        // Not bit-identical to processing all values in one stream: the rounding differs.
        void merge(const RunningStats& other);

        [[nodiscard]] std::size_t count() const noexcept { return count_; }
        [[nodiscard]] double mean() const noexcept { return mean_; }
        [[nodiscard]] double m2() const noexcept { return m2_; }

        // Sample variance M2 / (n - 1); NaN if n <= 1 (undefined).
        [[nodiscard]] double variance() const;

        // Population variance M2 / n; NaN if n == 0 (undefined).
        [[nodiscard]] double population_variance() const;

        void reset();
    };
} // namespace mcp
