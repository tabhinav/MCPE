#include "mcp/stats.hpp"

#include <limits>

namespace mcp {

void RunningStats::update(double value)
{
    ++count_;
    const double delta = value - mean_;
    mean_ += delta / static_cast<double>(count_);
    m2_ += delta * (value - mean_);
}

void RunningStats::merge(const RunningStats& other)
{
    if (other.count_ == 0) {
        return;
    }
    if (count_ == 0) {
        count_ = other.count_;
        mean_ = other.mean_;
        m2_ = other.m2_;
        return;
    }

    const std::size_t merged_count = count_ + other.count_;
    const double delta = other.mean_ - mean_;
    const double old_count = static_cast<double>(count_);
    const double other_count = static_cast<double>(other.count_);
    mean_ += delta * other_count / static_cast<double>(merged_count);
    m2_ += other.m2_ + delta * delta * old_count * other_count / static_cast<double>(merged_count);
    count_ = merged_count;
}

double RunningStats::variance() const
{
    // if n <= 1, variance is undefined (NaN)
    return count_ > 1 ? m2_ / static_cast<double>(count_ - 1) : std::numeric_limits<double>::quiet_NaN();
}

double RunningStats::population_variance() const
{
    // if n == 0, population variance is undefined (NaN)
    return count_ > 0 ? m2_ / static_cast<double>(count_) : std::numeric_limits<double>::quiet_NaN();
}

void RunningStats::reset()
{
    count_ = 0;
    mean_ = 0.0;
    m2_ = 0.0;
}

double RunningCovariance::var_x() const
{
    return count_ > 1 ? m2_x_ / static_cast<double>(count_ - 1) : std::numeric_limits<double>::quiet_NaN();
}

double RunningCovariance::var_y() const
{
    return count_ > 1 ? m2_y_ / static_cast<double>(count_ - 1) : std::numeric_limits<double>::quiet_NaN();
}

double RunningCovariance::covariance() const
{
    return count_ > 1 ? co_moment_ / static_cast<double>(count_ - 1) : std::numeric_limits<double>::quiet_NaN();
}

void RunningCovariance::update(double x, double y)
{
    ++count_;
    const double n = static_cast<double>(count_);
    const double dx = x - mean_x_;
    const double dy = y - mean_y_;
    mean_x_ += dx / n;
    mean_y_ += dy / n;

    m2_x_ += dx * (x - mean_x_);
    m2_y_ += dy * (y - mean_y_);
    co_moment_ += dx * (y - mean_y_);
}

void RunningCovariance::merge(const RunningCovariance& other)
{
    if (other.count_ == 0) {
        return;
    }
    if (count_ == 0) {
        count_ = other.count_;
        mean_x_ = other.mean_x_;
        mean_y_ = other.mean_y_;
        m2_x_ = other.m2_x_;
        m2_y_ = other.m2_y_;
        co_moment_ = other.co_moment_;
        return;
    }

    const double n_a = static_cast<double>(count_);
    const double n_b = static_cast<double>(other.count_);

    const double n = n_a + n_b;
    const double dx = other.mean_x_ - mean_x_;
    const double dy = other.mean_y_ - mean_y_;

    mean_x_ += dx * n_b / n;
    mean_y_ += dy * n_b / n;

    m2_x_ += other.m2_x_ + dx * dx * n_a * n_b / n;
    m2_y_ += other.m2_y_ + dy * dy * n_a * n_b / n;
    co_moment_ += other.co_moment_ + dx * dy * n_a * n_b / n;
    count_ += other.count_;
}

void RunningCovariance::reset()
{
    count_ = 0;
    mean_x_ = 0.0;
    mean_y_ = 0.0;
    m2_x_ = 0.0;
    m2_y_ = 0.0;
    co_moment_ = 0.0;
}

} // namespace mcp
