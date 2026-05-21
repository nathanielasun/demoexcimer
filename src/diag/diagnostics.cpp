#include "demoexcimer/diag/diagnostics.h"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace demoexcimer {

DistributionStats make_distribution(std::vector<double> samples, std::size_t bin_count) {
    DistributionStats stats;
    stats.samples = std::move(samples);

    if (stats.samples.empty()) {
        stats.bins.assign(bin_count, {});
        return stats;
    }

    auto minmax = std::minmax_element(stats.samples.begin(), stats.samples.end());
    stats.min = *minmax.first;
    stats.max = *minmax.second;
    stats.mean = std::accumulate(stats.samples.begin(), stats.samples.end(), 0.0) /
        static_cast<double>(stats.samples.size());

    double variance = 0.0;
    for (double value : stats.samples) {
        const double delta = value - stats.mean;
        variance += delta * delta;
    }

    stats.stddev = std::sqrt(variance / static_cast<double>(stats.samples.size()));

    if (bin_count == 0) {
        return stats;
    }

    double low = stats.min;
    double high = stats.max;

    if (low == high) {
        const double pad = (low == 0.0) ? 0.5 : std::abs(low) * 0.05;
        low -= pad;
        high += pad;
    }

    const double width = (high - low) / static_cast<double>(bin_count);
    stats.bins.assign(bin_count, {});

    for (std::size_t i = 0; i < bin_count; ++i) {
        stats.bins[i].low = low + width * static_cast<double>(i);
        stats.bins[i].high = (i + 1 == bin_count)
            ? high
            : low + width * static_cast<double>(i + 1);
    }

    for (double value : stats.samples) {
        std::size_t index = 0;
        if (width > 0.0) {
            index = static_cast<std::size_t>((value - low) / width);
            index = std::min(index, bin_count - 1);
        }
        stats.bins[index].count++;
    }

    return stats;
}

}  // namespace demoexcimer
