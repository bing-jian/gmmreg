// Accuracy tests for rigid registration on real 3D scans with ground truth:
// the Stanford bunny range scans (testdata/bunny_data, see its README).
//
// Six scans were taken on a turntable, named by nominal angle (bun000,
// bun045, bun090, bun180, bun270, bun315), with known poses. The four
// neighbouring pairs 34-56 degrees apart are registered in both directions.
// A case succeeds if the rotation error is below 16.22 degrees, the paper's
// criterion (cos(error / 2) > 0.99, TPAMI 2011 Table 2).
//
// The outlier test follows the paper's bunny experiment (Section 6.1.2):
// bun000 is registered to bun045 after adding points drawn uniformly inside
// its bounding box, up to 50% of the contaminated model.
//
// The rotation is read off the result by fitting it to the model points
// (the transformed model is an exact rigid motion of the model), so the
// test doesn't depend on how the parameters are stored.
#include <gtest/gtest.h>
#include <vnl/vnl_inverse.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "golden/golden_cases.h"

namespace {

using gmmreg::golden::Mat3;
using gmmreg::golden::Mat4;

constexpr char kDataDir[] = ".";  // tests run in C++/testdata

struct PairTier {
  const char* name;
  std::vector<std::pair<std::string, std::string>> pairs;  // registered both ways
  int min_successes;
  double max_success_error;  // degrees, for every successful case
};

class BunnyRigidTest : public ::testing::TestWithParam<PairTier> {};

TEST_P(BunnyRigidTest, RecoversTurntableRotation) {
  const PairTier& t = GetParam();
  const auto poses = gmmreg::golden::LoadBunnyPoses(kDataDir);
  ASSERT_EQ(poses.size(), 6u);
  int successes = 0, cases = 0;
  double sum_error = 0;
  for (const auto& p : t.pairs) {
    for (const auto& [a, b] : {p, std::make_pair(p.second, p.first)}) {
      const auto r =
          gmmreg::golden::RunBunnyPair(kDataDir, a, b, poses, std::string("bunny_") + t.name);
      EXPECT_TRUE(r.ok) << a << " -> " << b;
      const bool ok = r.ok && r.rotation_error < gmmreg::golden::DragonSuccessDegrees();
      std::printf("  %s -> %s: rotation error %7.2f deg, RMS %8.2f mm%s\n", a.c_str(), b.c_str(),
                  r.rotation_error, r.rms, ok ? "" : "  (failed)");
      ++cases;
      if (ok) {
        ++successes;
        sum_error += r.rotation_error;
        EXPECT_LT(r.rotation_error, t.max_success_error) << a << " -> " << b;
      }
    }
  }
  std::printf("  %s: %d/%d succeeded, mean error of successes %.2f deg\n", t.name, successes, cases,
              successes ? sum_error / successes : 0.0);
  EXPECT_GE(successes, t.min_successes);
}

// Measured 2026-12-24 (identical at 1 and 12 threads): 6/8 succeed, within
// 0.54 deg (mean 0.39); bun045 <-> bun090 (55.9 deg apart) fails both ways at
// about 110 deg. The two 90-degree pairs (bun090 <-> bun180 <-> bun270)
// succeed on none of their 4 cases (34-77 deg), so they aren't tested. The
// threshold allows one fewer success.
INSTANTIATE_TEST_SUITE_P(
    Separations, BunnyRigidTest,
    ::testing::Values(PairTier{
        "near",
        {{"bun000", "bun045"}, {"bun045", "bun090"}, {"bun270", "bun315"}, {"bun315", "bun000"}},
        5,
        1.5}),
    [](const ::testing::TestParamInfo<PairTier>& info) { return std::string(info.param.name); });

struct OutlierCase {
  int percent;
  double max_error;  // degrees
};

class BunnyOutlierTest : public ::testing::TestWithParam<OutlierCase> {};

TEST_P(BunnyOutlierTest, AlignsDespiteUniformOutliers) {
  const OutlierCase& c = GetParam();
  const auto poses = gmmreg::golden::LoadBunnyPoses(kDataDir);
  const auto r =
      gmmreg::golden::RunBunnyPair(kDataDir, "bun000", "bun045", poses,
                                   "bunny_outliers_" + std::to_string(c.percent), c.percent);
  ASSERT_TRUE(r.ok);
  std::printf("  %d%% outliers: rotation error %.2f deg, RMS %.2f mm\n", c.percent,
              r.rotation_error, r.rms);
  EXPECT_LT(r.rotation_error, c.max_error);
}

// Measured 2026-12-24 (identical at 1 and 12 threads): 0.25-0.26 deg and
// RMS 0.23-0.24 mm at every level, as the paper reports ("quite accurately
// even when the percentage of random points is increased to 50%").
INSTANTIATE_TEST_SUITE_P(Percentages, BunnyOutlierTest,
                         ::testing::Values(OutlierCase{0, 1.0}, OutlierCase{10, 1.0},
                                           OutlierCase{20, 1.0}, OutlierCase{30, 1.0},
                                           OutlierCase{40, 1.0}, OutlierCase{50, 1.0}),
                         [](const ::testing::TestParamInfo<OutlierCase>& info) {
                           return std::to_string(info.param.percent) + "pct";
                         });

// The ground truth itself: the true transform maps bun000 onto bun045
// closely where they overlap, and the angle between them is 34.3 degrees
// (the names are nominal).
TEST(BunnyData, PosesAlignNeighbouringScans) {
  const auto poses = gmmreg::golden::LoadBunnyPoses(kDataDir);
  const Mat4 T = poses.at("bun045") * vnl_inverse(poses.at("bun000"));
  Mat3 R;
  for (int r = 0; r < 3; ++r)
    for (int c = 0; c < 3; ++c) R(r, c) = T(r, c);
  EXPECT_NEAR(gmmreg::golden::RotationAngleDegrees(R), 34.3, 0.5);

  const vnl_matrix<double> a = gmmreg::golden::LoadBunnyView(kDataDir, "bun000");
  const vnl_matrix<double> b = gmmreg::golden::LoadBunnyView(kDataDir, "bun045");
  int close = 0;
  for (unsigned i = 0; i < a.rows(); ++i) {
    double p[3];
    for (int r = 0; r < 3; ++r)
      p[r] = T(r, 0) * a(i, 0) + T(r, 1) * a(i, 1) + T(r, 2) * a(i, 2) + T(r, 3);
    double best = 1e9;
    for (unsigned j = 0; j < b.rows(); ++j) {
      double d2 = 0;
      for (int k = 0; k < 3; ++k) d2 += (p[k] - b(j, k)) * (p[k] - b(j, k));
      best = std::min(best, d2);
    }
    close += std::sqrt(best) < 0.003;  // within one voxel
  }
  EXPECT_GT(double(close) / a.rows(), 0.6);
}

}  // namespace
