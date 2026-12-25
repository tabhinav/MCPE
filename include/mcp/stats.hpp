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

// Running count, means, M2s and co-moment of a stream of pairs (x, y).
// Same approach as RunningStats, extended to two variables: Welford-style updates and
// Chan-style merging. Used for the control variate, whose coefficient is
// beta = Cov(Y, X) / Var(X) (X = terminal price S_T, Y = payoff).
class RunningCovariance {
private:
    std::size_t count_ = 0;
    double mean_x_ = 0.0;
    double mean_y_ = 0.0;
    double m2_x_ = 0.0;       // sum of (x - mean_x)^2
    double m2_y_ = 0.0;       // sum of (y - mean_y)^2
    double co_moment_ = 0.0;  // sum of (x - mean_x)(y - mean_y); M2 is its special case y = x

public:
    RunningCovariance() = default;

    // Welford's update for pairs: adds one (x, y) in O(1) without storing the data.
    // dx and dy are taken from the OLD means; the means are then updated; each M2 adds
    // d * (value - NEW mean), and the co-moment adds dx * (y - NEW mean_y).
    // Avoids the naive formula sum(x*y) - sum(x)*sum(y)/n, which suffers the same
    // cancellation as the naive variance when the means are large relative to the spread.
    void update(double x, double y);

    // Chan's formula for pairs: combines the summaries of two independent batches in O(1),
    // without the raw data. With dx, dy the differences of the two batches' means:
    //   M2_x += M2_x(other) + dx^2 * n_a * n_b / n   (and likewise for y)
    //   C    += C(other)    + dx * dy * n_a * n_b / n
    // Lets each block of paths keep its own RunningCovariance (multithreading in M5).
    // Not bit-identical to processing all pairs in one stream: the rounding differs.
    void merge(const RunningCovariance& other);

    [[nodiscard]] std::size_t count() const noexcept { return count_; }
    [[nodiscard]] double mean_x() const noexcept { return mean_x_; }
    [[nodiscard]] double mean_y() const noexcept { return mean_y_; }

    // Sample variance of x, M2_x / (n - 1); NaN if n <= 1 (undefined).
    [[nodiscard]] double var_x() const;

    // Sample variance of y, M2_y / (n - 1); NaN if n <= 1 (undefined).
    [[nodiscard]] double var_y() const;

    // Sample covariance of x and y, C / (n - 1); NaN if n <= 1 (undefined).
    [[nodiscard]] double covariance() const;

    // Clears all accumulated data, as if newly constructed.
    void reset();
};
} // namespace mcp
