#include "mcp/stats.hpp"

#include <limits>

namespace mcp {

void RunningStats::update(double value) {
    ++count_;
    const double delta = value - mean_;
    mean_ += delta / static_cast<double>(count_);
    m2_ += delta * (value - mean_);
}

void RunningStats::merge(const RunningStats& other) {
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
    m2_ += other.m2_ + delta * delta * old_count * other_count /
        static_cast<double>(merged_count);
    count_ = merged_count;
}

double RunningStats::variance() const {
    // if n <= 1, variance is undefined (NaN)
    return count_ > 1 ? m2_ / static_cast<double>(count_ - 1) : std::numeric_limits<double>::quiet_NaN();
}

double RunningStats::population_variance() const {
    // if n == 0, population variance is undefined (NaN)
    return count_ > 0 ? m2_ / static_cast<double>(count_) : std::numeric_limits<double>::quiet_NaN();
}

void RunningStats::reset() {
    count_ = 0;
    mean_ = 0.0;
    m2_ = 0.0;
}

}  // namespace mcp
