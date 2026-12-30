// Accuracy tests for rigid registration on real RGB-D frames with ground
// truth: the Stanford lounge sequence (testdata/lounge_data, see its README).
//
// Each case registers a depth frame to the frame 5 later, with the settings
// of expts/lounge.ini (no normalization, sigma 0.1 then 0.05 metres, 20
// function evaluations each), as in docs/lounge_results.md. The committed
// subset is 8 such pairs spread over the 3000-frame sequence; bench_golden's
// lounge groups run the full sets of that document.
//
// The rotation is read off the result by fitting it to the model points, so
// the test doesn't depend on how the parameters are stored.
#include <gtest/gtest.h>
#include <vnl/vnl_inverse.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "gmmreg/utils/io_utils.h"
#include "golden/golden_cases.h"

namespace {

using gmmreg::golden::Mat3;
using gmmreg::golden::Mat4;

constexpr char kFramesDir[] = "./lounge_data";  // tests run in C++/testdata

// Measured 2026-12-24: errors 0.23-1.26 deg (1 -> 6 is 0.89, 1601 -> 1606 is
// 1.26, both where the camera turned about 9 deg), mean 0.52 deg.
constexpr double kMaxError = 2.5;      // degrees, every pair
constexpr double kMaxMeanError = 1.0;  // degrees, mean over the pairs

TEST(LoungeTest, RecoversCameraMotion) {
  const auto poses = gmmreg::golden::LoadLoungePoses(kFramesDir);
  ASSERT_EQ(poses.size(), 2 * gmmreg::golden::LoungeSubsetPairs().size());
  double sum = 0;
  int n = 0;
  for (const auto& [a, b] : gmmreg::golden::LoungeSubsetPairs()) {
    const auto r = gmmreg::golden::RunLoungePair(kFramesDir, a, b, poses, "lounge");
    ASSERT_TRUE(r.ok) << a << " -> " << b;
    const Mat4 T = vnl_inverse(poses.at(b)) * poses.at(a);
    Mat3 R;
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j) R(i, j) = T(i, j);
    std::printf("  %4d -> %4d: camera turned %5.2f deg, rotation error %5.2f deg, %6.1f ms\n", a, b,
                gmmreg::golden::RotationAngleDegrees(R), r.rotation_error, r.registration_ms);
    EXPECT_LT(r.rotation_error, kMaxError) << a << " -> " << b;
    sum += r.rotation_error;
    ++n;
  }
  std::printf("  mean rotation error %.2f deg over %d pairs\n", sum / n, n);
  EXPECT_LT(sum / n, kMaxMeanError);
}

// The ground truth itself: the true transform maps frame 1 onto frame 6
// closely where they overlap.
TEST(LoungeData, PosesAlignFramesFiveApart) {
  const auto poses = gmmreg::golden::LoadLoungePoses(kFramesDir);
  const Mat4 T = vnl_inverse(poses.at(6)) * poses.at(1);
  vnl_matrix<double> a, b;
  ASSERT_GT(gmmreg::LoadMatrixFromTxt((std::string(kFramesDir) + "/frame_00001.txt").c_str(), a),
            0);
  ASSERT_GT(gmmreg::LoadMatrixFromTxt((std::string(kFramesDir) + "/frame_00006.txt").c_str(), b),
            0);
  std::vector<double> nearest;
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
    nearest.push_back(std::sqrt(best));
  }
  std::nth_element(nearest.begin(), nearest.begin() + nearest.size() / 2, nearest.end());
  EXPECT_LT(nearest[nearest.size() / 2], 0.065 / 2);  // median gap under half a voxel
}

}  // namespace
