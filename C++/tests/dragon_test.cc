// Accuracy tests for rigid registration on real 3D scans with ground truth:
// the Stanford dragon "stand" scans (testdata/dragon_data, see its README).
//
// The 15 scans were taken 24 degrees apart on a turntable, with known poses.
// Each case registers one scan (model) to the scan `separation` degrees
// further round (scene), over all 15 starting scans. A case succeeds if the
// rotation error is below 16.22 degrees, the paper's criterion
// (cos(error / 2) > 0.99, TPAMI 2011 Table 2). Larger separations mean less
// overlap and a larger rotation to recover, so fewer cases succeed.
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

#include "golden/golden_cases.h"

namespace {

using gmmreg::golden::Mat3;
using gmmreg::golden::Mat4;

constexpr char kDataDir[] = ".";  // tests run in C++/testdata

struct Tier {
  int separation;            // degrees between model and scene
  int min_successes;         // out of 15
  double max_success_error;  // degrees, for every successful case
};

class DragonRigidTest : public ::testing::TestWithParam<Tier> {};

TEST_P(DragonRigidTest, RecoversTurntableRotation) {
  const Tier& t = GetParam();
  const auto poses = gmmreg::golden::LoadDragonPoses(kDataDir);
  ASSERT_EQ(poses.size(), 15u);
  int successes = 0;
  double sum_error = 0;
  for (const auto& kv : poses) {
    const int a = kv.first, b = (a + t.separation) % 360;
    const auto r = gmmreg::golden::RunDragonPair(kDataDir, a, b, poses,
                                                 "dragon_" + std::to_string(t.separation));
    EXPECT_TRUE(r.ok) << a << " -> " << b;
    const bool ok = r.ok && r.rotation_error < gmmreg::golden::DragonSuccessDegrees();
    std::printf("  %3d -> %3d: rotation error %7.2f deg, RMS %8.2f mm%s\n", a, b, r.rotation_error,
                r.rms, ok ? "" : "  (failed)");
    if (ok) {
      ++successes;
      sum_error += r.rotation_error;
      EXPECT_LT(r.rotation_error, t.max_success_error) << a << " -> " << b;
    }
  }
  std::printf("  %d deg: %d/15 succeeded, mean error of successes %.2f deg\n", t.separation,
              successes, successes ? sum_error / successes : 0.0);
  EXPECT_GE(successes, t.min_successes);
}

// Measured 2026-12-19 (identical at 1 and 12 threads):
//   24 deg: 15/15 succeed, all within 1.1 deg (mean 0.37);
//   48 deg: 10/15, successes within 1.4 deg (mean 0.45);
//   72 deg: 7/15, successes within 1 deg except one at 11.3 (mean 2.08).
// With the quaternion gradient fixed (2026-12-24), 336 -> 48 also succeeds
// (179.1 -> 0.2 deg), so 72 deg is 8/15 (mean 1.85); the rest is unchanged.
// 96 deg succeeds on none of the 15, so it isn't tested. Thresholds allow one
// fewer success at 48 deg and two fewer at 72 deg.
INSTANTIATE_TEST_SUITE_P(Separations, DragonRigidTest,
                         ::testing::Values(Tier{24, 15, 2.0}, Tier{48, 9, 2.5},
                                           Tier{72, 6, gmmreg::golden::DragonSuccessDegrees()}),
                         [](const ::testing::TestParamInfo<Tier>& info) {
                           return std::to_string(info.param.separation) + "deg";
                         });

// The ground truth itself: the true transform maps view 0 onto view 24
// closely where they overlap, and the angle between them is 24 degrees.
TEST(DragonData, PosesAlignNeighbouringViews) {
  const auto poses = gmmreg::golden::LoadDragonPoses(kDataDir);
  const Mat4 T = poses.at(24) * vnl_inverse(poses.at(0));
  Mat3 R;
  for (int r = 0; r < 3; ++r)
    for (int c = 0; c < 3; ++c) R(r, c) = T(r, c);
  EXPECT_NEAR(gmmreg::golden::RotationAngleDegrees(R), 24.0, 0.5);

  const vnl_matrix<double> a = gmmreg::golden::LoadDragonView(kDataDir, 0);
  const vnl_matrix<double> b = gmmreg::golden::LoadDragonView(kDataDir, 24);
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
    close += std::sqrt(best) < 0.005;  // within one voxel
  }
  EXPECT_GT(double(close) / a.rows(), 0.6);
}

}  // namespace
