// First-span estimation for copying a grid onto an adjacent sheet.
// All distances and coordinates are in volume voxels. No instance IDs are used.
#pragma once

#include <opencv2/core.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <utility>
#include <vector>

namespace vc::first_span {

using Points = cv::Mat_<cv::Vec3f>;
using Mask = cv::Mat_<unsigned char>;
using Spans = cv::Mat_<cv::Vec2f>; // first and last observed foreground distances, zero on a miss

struct RaySearch {
    double step;
    double max_distance;
    double threshold;
    double exit_threshold;
    int exit_count;
    int clearance_steps;
    std::array<int, 3> shape_zyx;

    bool contains(const cv::Vec3d& p) const
    {
        for (int i = 0; i < 3; ++i)
            if (!(p[i] >= 0. && p[i] < shape_zyx[2 - i])) return false;
        return true;
    }

    // Sample the binary mask at integer voxel centers. Trilinear sampling at a
    // fractional position would move the threshold crossing when 1 becomes 255.
    // A ray ending inside foreground contributes only its observed portion.
    template <typename Sample>
    cv::Vec2f trace(const cv::Vec3d& start, const cv::Vec3d& normal, Sample sample) const
    {
        cv::Vec2f span{};
        int below = 0;
        if (!contains(start) || max_distance <= 0.) return span;
        // A miss at the source is not an exit. A source displaced into air
        // can otherwise generate a confident copy of the very same sheet.
        // Accept a one-voxel registration error along either normal.
        double entry = -1.;
        for (double offset : {0., -1., 1.}) {
            if (std::abs(offset) > max_distance) continue;
            cv::Vec3d p = start + normal * offset;
            for (int i = 0; i < 3; ++i) p[i] = std::nearbyint(p[i]);
            if (!contains(p)) continue;
            const double value = sample(p);
            if (!std::isfinite(value)) return span;
            if (value >= threshold) {
                entry = std::max(0., offset);
                break;
            }
        }
        if (entry < 0) return span;
        for (int k = std::max(1, clearance_steps); k * step <= max_distance; ++k) {
            const double t = k * step;
            if (t <= entry) continue;
            cv::Vec3d p = start + normal * t;
            for (int i = 0; i < 3; ++i) p[i] = std::nearbyint(p[i]);
            if (!contains(p)) break;
            const double value = sample(p);
            if (!std::isfinite(value)) break;
            if (below < exit_count) {
                below = value <= exit_threshold ? below + 1 : 0;
            } else if (value >= threshold) {
                if (span[0] == 0) span[0] = static_cast<float>(t);
                span[1] = static_cast<float>(t);
            } else if (span[0] > 0) {
                break;
            }
        }
        return span;
    }
};

inline float midpoint(const cv::Vec2f& span)
{
    return 0.5f * (span[0] + span[1]);
}

inline void stabilizeNormals(Points& normals, const Mask& valid)
{
    // Never let opposite faces across a sharp bend cancel one another.
    Points filtered = normals.clone();
    #pragma omp parallel for schedule(static)
    for (int r = 0; r < normals.rows; ++r) {
        for (int c = 0; c < normals.cols; ++c) {
            if (!valid(r, c)) continue;
            cv::Vec3f sum{};
            for (int y = std::max(0, r - 2); y <= std::min(normals.rows - 1, r + 2); ++y)
                for (int x = std::max(0, c - 2); x <= std::min(normals.cols - 1, c + 2); ++x)
                    if (valid(y, x) && normals(y, x).dot(normals(r, c)) > 0.8f)
                        sum += normals(y, x);
            const float length = static_cast<float>(cv::norm(sum));
            if (length > 0) filtered(r, c) = sum * (1.f / length);
        }
    }
    normals = std::move(filtered);
}

// The median is a local spacing estimate. A very early hit may be a split
// within the starting sheet. A late hit may be the first layer beyond a hole.
// Keep late observations weakly, to allow genuine increases in local spacing.
inline float seedDepth(const cv::Vec2f& span, float median, float& confidence)
{
    if (span[0] <= 0) {
        confidence = 0.f;
        return median;
    }
    const float center = midpoint(span);
    const bool early = center < 0.65f * median;
    confidence = early || center > 1.45f * median ? 0.15f : 1.f;
    const float quarter = 0.25f * (span[1] - span[0]);
    return early ? median : std::clamp(median, center - quarter, center + quarter);
}

// Relax the full displacement between sheets. Averaging just depth cannot
// correct lateral bunching when neighboring normals converge. Each pass reads
// the previous field, so the result is independent of traversal order.
inline void relax(const Points& source, const Mask& valid, const Spans& spans,
                  Points& normals, cv::Mat_<float>& depths, float maxDistance, bool fill)
{
    const int rows = source.rows, cols = source.cols;
    cv::Mat_<float> confidence(rows, cols, -1.f);
    Points displacement(rows, cols, cv::Vec3f{});
    Points next(rows, cols);
    for (int r = 0; r < rows; ++r) {
        for (int c = 0; c < cols; ++c) {
            const auto span = spans(r, c);
            if (!valid(r, c) || !(depths(r, c) > 0) || (!fill && span[0] == 0)) {
                depths(r, c) = -1.f;
                continue;
            }
            depths(r, c) = seedDepth(span, depths(r, c), confidence(r, c));
            displacement(r, c) = normals(r, c) * depths(r, c);
        }
    }
    for (int pass = 0; pass < 6; ++pass) {
        #pragma omp parallel for schedule(static)
        for (int r = 0; r < rows; ++r) {
            for (int c = 0; c < cols; ++c) {
                const float trust = confidence(r, c);
                if (trust < 0) continue;
                const cv::Vec3f p = source(r, c), n = normals(r, c);
                const float depth = depths(r, c);
                const cv::Vec3f seed = n * depth;
                float total = 0;
                cv::Vec3f mean{}, meanSource{};
                for (int y = std::max(0, r - 1); y <= std::min(rows - 1, r + 1); ++y) {
                    for (int x = std::max(0, c - 1); x <= std::min(cols - 1, c + 1); ++x) {
                        if ((y == r && x == c) || confidence(y, x) < 0) continue;
                        if (n.dot(normals(y, x)) <= 0.5f) continue;
                        const auto q = source(y, x);
                        const float distance = static_cast<float>(cv::norm(p - q));
                        if (!(distance > 1.e-6f)) continue;
                        const auto neighborSeed = normals(y, x) * depths(y, x);
                        const float jump = n.dot(seed - neighborSeed) / (0.35f * depth);
                        float weight = (0.35f + 0.65f * confidence(y, x)) / distance;
                        weight /= 1.f + jump * jump;
                        mean += displacement(y, x) * weight;
                        meanSource += q * weight;
                        total += weight;
                    }
                }
                if (total <= 0) {
                    next(r, c) = displacement(r, c);
                    continue;
                }
                mean *= 1.f / total;
                meanSource *= 1.f / total;
                const float z = n.dot(mean);
                const auto tangent = mean - z * n;
                const float hold = 0.30f * (0.15f + 0.85f * trust);
                float target = z + hold * (depth - z) + 0.5f * (1 - hold) * n.dot(meanSource - p);
                if (trust == 1.f) {
                    const auto span = spans(r, c);
                    const float mid = midpoint(span), margin = 0.4f * (span[1] - span[0]);
                    target += 0.5f * (std::clamp(target, mid - margin, mid + margin) - target);
                }
                next(r, c) = target * n + 0.82f * tangent;
            }
        }
        std::swap(displacement, next);
    }
    for (int r = 0; r < rows; ++r) {
        for (int c = 0; c < cols; ++c) {
            if (confidence(r, c) < 0) continue;
            const auto d = displacement(r, c);
            const float length = static_cast<float>(cv::norm(d));
            if (!(d.dot(normals(r, c)) > 0) || !std::isfinite(length) || !(length > 0)) {
                depths(r, c) = -1.f;
                continue;
            }
            normals(r, c) = d * (1.f / length);
            depths(r, c) = std::min(maxDistance, length);
        }
    }
}

// Work at about five voxels per interval, but return a mesh at the original
// pitch. Bound the extra working set even for stitched input surfaces.
inline int subdivisions(cv::Size size, cv::Vec2f scale)
{
    if (size.width < 2 || size.height < 2 ||
        !(scale[0] > 0 && scale[1] > 0)) return 1;
    const double pitch = 1. / std::max(scale[0], scale[1]);
    int count = pitch >= 15 ? 4 : pitch >= 7.5 ? 2 : 1;
    constexpr double budget = 4'000'000;
    while (count > 1 && ((size.width - 1.) * count + 1.) *
           ((size.height - 1.) * count + 1.) > budget) count /= 2;
    return count;
}

// A surface can pass a point twice, and one sheet can split into two
// foreground runs. Require a local group of compatible measurements before
// fitting a coarse vertex. Count misses in the first fraction, not the second.
// Single-sample spans can support a uniformly thin mask on their own.
template <typename Valid>
bool corroborated(const Points& source, const Spans& spans, int cy, int cx, float depth, Valid valid)
{
    const float tolerance = std::max(1.5f, 0.25f * depth);
    int available = 0, observed = 0, wide = 0, agree = 0, wideAgree = 0;
    for (int r = std::max(0, cy - 3); r <= std::min(source.rows - 1, cy + 3); ++r) {
        for (int c = std::max(0, cx - 3); c <= std::min(source.cols - 1, cx + 3); ++c) {
            if (!valid(source(r, c))) continue;
            ++available;
            const auto span = spans(r, c);
            if (span[0] <= 0) continue;
            ++observed;
            const bool extended = span[1] - span[0] >= 1.f;
            if (extended) ++wide;
            if (std::abs(midpoint(span) - depth) < tolerance) {
                ++agree;
                if (extended) ++wideAgree;
            }
        }
    }
    const int votes = wide ? wideAgree : agree;
    return votes >= 2 && 5 * votes >= available && 5 * votes >= 2 * observed;
}

// Fit the subsampled surface at the native pitch. Never restore a missing
// center point here. The caller has already applied the user's fill setting.
template <typename Valid>
Points fitGrid(const Points& source, const Points& sampledSource, const Points& target,
               const Spans& spans, int count, const RaySearch& search, Valid valid)
{
    const int h = source.rows, w = source.cols, radius = count / 2;
    const cv::Vec3f missing{-1.f, -1.f, -1.f};
    Points fit(h, w, missing);
    for (int r = 0; r < h; ++r) {
        for (int c = 0; c < w; ++c) {
            const int cy = r * count, cx = c * count;
            if (!valid(source(r, c)) || !valid(target(cy, cx))) continue;
            float weight = 0.f;
            cv::Vec3f mean{};
            for (int y = std::max(0, cy - radius); y <= std::min(target.rows - 1, cy + radius); ++y) {
                for (int x = std::max(0, cx - radius); x <= std::min(target.cols - 1, cx + radius); ++x) {
                    if (!valid(sampledSource(y, x))) continue;
                    const int d2 = (y - cy) * (y - cy) + (x - cx) * (x - cx);
                    const float k = std::exp(-2.f * d2 / (radius * radius));
                    if (!valid(target(y, x))) continue;
                    mean += k * (target(y, x) - sampledSource(y, x));
                    weight += k;
                }
            }
            if (weight <= 0) continue;
            mean *= 1.f / weight;
            if (!corroborated(sampledSource, spans, cy, cx, float(cv::norm(mean)), valid)) continue;
            fit(r, c) = source(r, c) + mean;
        }
    }

    // Three lumped least-squares updates. Distribute interpolation residuals
    // to the four contributing vertices. Bound the influence of a distant hit.
    for (int pass = 0; pass < 3; ++pass) {
        Points residual(h, w, cv::Vec3f{});
        cv::Mat_<float> mass(h, w, 0.f);
        for (int y = 0; y < target.rows; ++y) {
            for (int x = 0; x < target.cols; ++x) {
                if (!valid(target(y, x))) continue;
                const int r = std::min(h - 2, y / count), c = std::min(w - 2, x / count);
                if (!valid(fit(r, c)) || !valid(fit(r, c + 1)) ||
                    !valid(fit(r + 1, c)) || !valid(fit(r + 1, c + 1))) continue;
                const float a = float(y) / count - r, b = float(x) / count - c;
                const auto estimate = fit(r, c) * ((1 - a) * (1 - b)) + fit(r, c + 1) * ((1 - a) * b)
                                    + fit(r + 1, c) * (a * (1 - b)) + fit(r + 1, c + 1) * (a * b);
                const auto delta = target(y, x) - estimate;
                const float trust = 6.f / std::max(6.f, static_cast<float>(cv::norm(delta)));
                for (int i = 0; i < 2; ++i) {
                    for (int j = 0; j < 2; ++j) {
                        const float k = (i ? a : 1 - a) * (j ? b : 1 - b) * trust;
                        residual(r + i, c + j) += k * delta;
                        mass(r + i, c + j) += k;
                    }
                }
            }
        }
        for (int r = 0; r < h; ++r)
            for (int c = 0; c < w; ++c)
                if (mass(r, c) > 0) fit(r, c) += residual(r, c) * (1.f / mass(r, c));
    }
    for (int r = 0; r < h; ++r) {
        for (int c = 0; c < w; ++c) {
            auto& p = fit(r, c);
            if (!search.contains(p) || cv::norm(p - source(r, c)) > search.max_distance ||
                (p - source(r, c)).dot(target(r * count, c * count) - source(r, c)) <= 0) p = missing;
        }
    }
    return fit;
}

// Use the same available quads on both sides. A missing boundary is not
// evidence that the surviving part of a sheet has shrunk. Measure in 3D.
template <typename Valid>
double areaScale(const Points& source, const Points& target, Valid valid)
{
    const auto faceArea = [&](const Points& grid, int r, int c) {
        const auto a = grid(r, c), b = grid(r, c + 1), d = grid(r + 1, c), e = grid(r + 1, c + 1);
        if (!valid(a) || !valid(b) || !valid(d) || !valid(e)) return 0.;
        return cv::norm((b - a).cross(d - a)) + cv::norm((d - e).cross(b - e));
    };
    std::vector<float> ratios;
    for (int r = 0; r + 1 < source.rows; ++r) {
        for (int c = 0; c + 1 < source.cols; ++c) {
            const double a = faceArea(source, r, c), b = faceArea(target, r, c);
            if (a > 1.e-8 && b > 1.e-8) {
                ratios.push_back(static_cast<float>(b / a));
            }
        }
    }
    if (ratios.empty()) return 0.;
    // A jump can stretch a handful of quads arbitrarily. It must not set
    // the resolution, and thus memory use, of an entire projected sheet.
    const std::size_t larger = std::count_if(ratios.begin(), ratios.end(), [](float x) { return x > 1.f; });
    if (4 * std::min(larger, ratios.size() - larger) >= ratios.size()) return 1.;
    auto mid = ratios.begin() + ratios.size() / 2;
    std::nth_element(ratios.begin(), mid, ratios.end());
    return std::sqrt(*mid);
}

} // namespace vc::first_span
