#include "demoexcimer/core/math.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <sstream>

namespace demoexcimer {

double clamp_value(double value, double low, double high) {
    return std::max(low, std::min(value, high));
}

bool is_finite(double value) {
    return std::isfinite(value);
}

std::string format_double(double value, int precision) {
    std::ostringstream ss;
    ss << std::setprecision(precision) << value;
    return ss.str();
}

std::string format_duration(double seconds) {
    if (!is_finite(seconds) || seconds < 0.0) {
        return "estimating...";
    }

    std::ostringstream ss;
    if (seconds < 60.0) {
        ss << std::fixed << std::setprecision(1) << seconds << "s";
        return ss.str();
    }

    const auto total_seconds = static_cast<long long>(std::llround(seconds));
    const long long hours = total_seconds / 3600;
    const long long minutes = (total_seconds % 3600) / 60;
    const long long secs = total_seconds % 60;

    if (hours > 0) {
        ss << hours << "h " << minutes << "m " << secs << "s";
    } else {
        ss << minutes << "m " << secs << "s";
    }

    return ss.str();
}

double positive_or_default(double value, double fallback) {
    return (is_finite(value) && value > 0.0) ? value : fallback;
}

double nonnegative_or_default(double value, double fallback) {
    return (is_finite(value) && value >= 0.0) ? value : fallback;
}

double seconds_now() {
    using clock = std::chrono::steady_clock;
    static const auto start = clock::now();
    const auto now = clock::now();
    return std::chrono::duration<double>(now - start).count();
}

}  // namespace demoexcimer
