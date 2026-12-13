#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include <doctest/doctest.h>

#include "NeighborFirstSpan.hpp"

#include <limits>
#include <stdexcept>

using namespace vc::first_span;

TEST_CASE("A binary ray must exit its source before entering the first observed sheet")
{
    RaySearch search{1., 32., 1., 0.5, 2, 1, {32, 16, 12}};
    for (double amplitude : {1., 255.}) {
        auto sample = [=](const cv::Vec3d& p) {
            REQUIRE(p[0] == 6);
            REQUIRE(p[1] == 5);
            const int z = static_cast<int>(p[2]);
            REQUIRE(p[2] == z);
            // A one-voxel gap still belongs to the source at this exit_count.
            return (z <= 4 || z == 6 || (z >= 13 && z <= 17) || z >= 24) ? amplitude : 0.;
        };
        const auto span = search.trace({6.2, 4.8, 2.2}, {0., 0., 1.}, sample);
        CHECK(span[0] == 11.f);
        CHECK(span[1] == 15.f);
        CHECK(midpoint(span) == 13.f);
        const auto inward = search.trace({6., 5., 27.}, {0., 0., -1.}, sample);
        CHECK(inward[0] == 10.f);
        CHECK(inward[1] == 14.f);
    }
}

TEST_CASE("Ray search respects clearance, fractional distance, volume bounds and unavailable data")
{
    RaySearch search{1.5, 5.9, 1., 0.5, 1, 2, {64, 8, 7}};
    int reads = 0;
    auto span = search.trace({1., 2., 5.}, {0., 0., 1.}, [&](const cv::Vec3d& p) {
        if (p[2] == 5.) return 1.;
        ++reads;
        CHECK(p[2] >= 8.);
        CHECK(p[2] <= 10.);
        return p[2] >= 9. ? 255. : 0.;
    });
    CHECK(reads == 2);
    CHECK(span[0] == 4.5f);
    CHECK(span[1] == 4.5f);
    search = {1., 80., 1., 0.5, 1, 0, {64, 8, 7}};
    span = search.trace({4., 2., 5.}, {1., 0., 0.}, [](const cv::Vec3d& p) {
        REQUIRE(p[0] < 7.);
        return p[0] == 4. || p[0] == 6. ? 1. : 0.;
    });
    CHECK(midpoint(span) == 2.f);
    const auto miss = search.trace({2., 2., 0.}, {0., 0., 1.}, [](const cv::Vec3d& p) {
        if (p[2] == 2) return std::numeric_limits<double>::quiet_NaN();
        return p[2] == 0 || p[2] >= 4 ? 1. : 0.;
    });
    CHECK(midpoint(miss) == 0.f);
    const auto sheet = [](const cv::Vec3d& p) { return p[2] >= 15 && p[2] <= 20 ? 1. : 0.; };
    for (double z : {4., 13., 14., 15., 19., 20., 21.}) {
        const auto single = search.trace({2., 2., z}, {0., 0., 1.}, sheet);
        CHECK(single[0] == 0.f);
    }
    const auto close = search.trace({2., 2., 14.}, {0., 0., 1.}, [&](const cv::Vec3d& p) {
        return p[2] >= 26. ? 1. : sheet(p);
    });
    CHECK(close[0] == 12.f);
    CHECK_THROWS_AS(search.trace({2., 2., 0.}, {0., 0., 1.}, [](const auto&) -> double {
        throw std::runtime_error("read error");
    }), std::runtime_error);
}

TEST_CASE("An isolated source split cannot displace a parallel sheet, and holes remain optional")
{
    const cv::Vec3f n{0.f, 0.f, 1.f};
    Points source(7, 7);
    for (int y = 0; y < 7; ++y)
        for (int x = 0; x < 7; ++x)
            source(y, x) = {float(5 * x), float(5 * y), 4.f};
    Mask valid(7, 7, uchar(1));
    valid(4, 4) = 0;
    Spans spans(7, 7, cv::Vec2f(17, 23));
    spans(1, 1) = {5, 7};
    spans(3, 3) = {};
    for (bool fill : {false, true}) {
        cv::Mat_<float> median(7, 7, 20.f);
        Points normals(7, 7, n);
        normals(0, 6) = -n;
        stabilizeNormals(normals, valid);
        CHECK(normals(0, 6) == -n);
        CHECK(normals(1, 5) == n);
        relax(source, valid, spans, normals, median, 40.f, fill);
        CHECK(std::abs(median(1, 1) - 20.f) < 1.e-4f);
        CHECK(median(4, 4) < 0.f);
        if (fill) CHECK(std::abs(median(3, 3) - 20.f) < 1.e-4f);
        else CHECK(median(3, 3) < 0.f);
        CHECK(cv::norm(normals(2, 2) - n) < 1.e-6);
    }
}

TEST_CASE("The coarse fit preserves a continuous near sheet, a hole and the original pitch")
{
    const int count = subdivisions({5, 4}, {0.05f, 0.05f});
    REQUIRE(count == 4);
    CHECK(subdivisions({5, 4}, {0.10f, 0.10f}) == 2);
    CHECK(subdivisions({5, 4}, {0.25f, 0.25f}) == 1);
    CHECK(subdivisions({12000, 20000}, {0.05f, 0.05f}) == 1);
    CHECK(subdivisions({1, 10}, {0.05f, 0.05f}) == 1);
    const RaySearch search{1., 20., 1., 0.5, 1, 0, {128, 128, 128}};
    const cv::Vec3f missing{-1.f, -1.f, -1.f};
    const auto valid = [&](const cv::Vec3f& p) { return search.contains(p); };
    Points source(4, 5), sampled(13, 17), target(13, 17);
    Spans spans(13, 17, cv::Vec2f{7.f, 11.f});
    for (int y = 0; y < sampled.rows; ++y) {
        for (int x = 0; x < sampled.cols; ++x) {
            sampled(y, x) = {12.f + 5 * x, 18.f + 5 * y, 41.f};
            target(y, x) = {12.f + 5 * x, 18.f + 5 * y, 50.f};
            if (y % count == 0 && x % count == 0) source(y / count, x / count) = sampled(y, x);
        }
    }
    target(4, 4) = missing;
    auto fit = fitGrid(source, sampled, target, spans, count, search, valid);
    CHECK(fit.size() == source.size());
    CHECK(fit(1, 1) == missing);
    for (int r = 0; r < fit.rows; ++r)
        for (int c = 0; c < fit.cols; ++c)
            if (r != 1 || c != 1) CHECK(cv::norm(fit(r, c) - target(r * count, c * count)) < 1.e-4);
    CHECK(areaScale(source, fit, valid) == doctest::Approx(1.));
    fit.col(0).setTo(missing);
    for (auto& p : fit) if (valid(p)) p[0] *= 1.25f;
    CHECK(areaScale(source, fit, valid) == doctest::Approx(std::sqrt(1.25)));

    // A thin layer near the source is still valid. A disagreement with the
    // observed depths warrants a gap, even when the fit looks smooth.
    spans.setTo(cv::Vec2f{9.f, 9.f});
    CHECK(corroborated(sampled, spans, 8, 8, 9.f, valid));
    spans(cv::Rect(5, 5, 7, 7)).setTo(cv::Vec2f{18.f, 20.f});
    spans(cv::Rect(7, 7, 3, 3)).setTo(cv::Vec2f{7.f, 11.f});
    fit = fitGrid(source, sampled, target, spans, count, search, valid);
    CHECK(fit(2, 2) == missing);
    CHECK(valid(fit(0, 0)));
    target.setTo(cv::Vec3f{12.f, 18.f, 100.f});
    spans.setTo(cv::Vec2f{58.f, 60.f});
    fit = fitGrid(source, sampled, target, spans, count, search, valid);
    CHECK(areaScale(source, fit, valid) == 0.);
}
