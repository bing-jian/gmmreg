// Accuracy tests for rigid registration on real 3D scans with ground truth:
// the Stanford dragon "stand" scans (testdata/dragon_data, see its README).
//
// The 15 scans were taken 24 degrees apart on a turntable, with known poses.
// Each case registers one scan (model) to the scan `separation` degrees
// further round (scene), over all 15 starting scans. A case succeeds if the
// rotation error is below 16.26 degrees, the paper's criterion
// (cos(error / 2) > 0.99, TPAMI 2011 Table 2). Larger separations mean less
// overlap and a larger rotation to recover, so fewer cases succeed.
//
// The rotation is read off the result by fitting it to the model points
// (the transformed model is an exact rigid motion of the model), so the
// test doesn't depend on how the parameters are stored.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include <gtest/gtest.h>
#include <vnl/algo/vnl_svd.h>
#include <vnl/vnl_det.h>
#include <vnl/vnl_inverse.h>
#include <vnl/vnl_matrix.h>
#include <vnl/vnl_matrix_fixed.h>

#include "gmmreg_api.h"
#include "utils/io_utils.h"

namespace {

const char* kDataDir = "./dragon_data/";
const double kPi = 3.14159265358979323846;
const double kSuccessDegrees = 2 * std::acos(0.99) * 180 / kPi;  // 16.26

using Mat3 = vnl_matrix_fixed<double, 3, 3>;
using Mat4 = vnl_matrix_fixed<double, 4, 4>;

// World-to-scan pose of each view, keyed by its angle in degrees.
std::map<int, Mat4> LoadPoses() {
  std::map<int, Mat4> poses;
  std::ifstream in(std::string(kDataDir) + "poses.txt");
  for (std::string line; std::getline(in, line);) {
    std::istringstream row(line);
    int deg;
    row >> deg;
    Mat4 T;
    for (int i = 0; i < 4; ++i)
      for (int j = 0; j < 4; ++j) row >> T(i, j);
    poses[deg] = T;
  }
  return poses;
}

vnl_matrix<double> LoadView(int deg) {
  vnl_matrix<double> m;
  const std::string path = kDataDir + std::string("view_") + std::to_string(deg) + ".txt";
  EXPECT_GT(gmmreg::LoadMatrixFromTxt(path.c_str(), m), 0) << path;
  return m;
}

vnl_matrix<double> Apply(const Mat4& T, const vnl_matrix<double>& x) {
  vnl_matrix<double> y(x.rows(), 3);
  for (unsigned i = 0; i < x.rows(); ++i)
    for (unsigned r = 0; r < 3; ++r)
      y(i, r) = T(r, 0) * x(i, 0) + T(r, 1) * x(i, 1) + T(r, 2) * x(i, 2) + T(r, 3);
  return y;
}

// The rotation R minimizing sum |R (a_i - mean a) - (b_i - mean b)|^2.
Mat3 FitRotation(const vnl_matrix<double>& a, const vnl_matrix<double>& b) {
  double ma[3] = {0, 0, 0}, mb[3] = {0, 0, 0};
  for (unsigned i = 0; i < a.rows(); ++i)
    for (int k = 0; k < 3; ++k) { ma[k] += a(i, k) / a.rows(); mb[k] += b(i, k) / b.rows(); }
  vnl_matrix<double> H(3, 3, 0.0);  // sum (b_i - mb)(a_i - ma)^T
  for (unsigned i = 0; i < a.rows(); ++i)
    for (int r = 0; r < 3; ++r)
      for (int c = 0; c < 3; ++c) H(r, c) += (b(i, r) - mb[r]) * (a(i, c) - ma[c]);
  vnl_svd<double> svd(H);
  vnl_matrix<double> U = svd.U(), V = svd.V();
  vnl_matrix<double> D(3, 3, 0.0);
  D(0, 0) = D(1, 1) = 1;
  D(2, 2) = vnl_det(vnl_matrix_fixed<double, 3, 3>(U * V.transpose())) < 0 ? -1 : 1;
  return Mat3((U * D * V.transpose()).data_block());
}

double RotationAngleDegrees(const Mat3& R) {
  double c = (R(0, 0) + R(1, 1) + R(2, 2) - 1) / 2;
  return std::acos(std::max(-1.0, std::min(1.0, c))) * 180 / kPi;
}

struct Result {
  double rotation_error;  // degrees
  double rms;             // millimetres, transformed model vs. true positions
};

Result RegisterPair(int a, int b, const std::map<int, Mat4>& poses, const std::string& prefix) {
  const std::string config = prefix + ".toml";
  const std::string transformed = "./" + prefix + "_transformed.txt";
  {
    std::ofstream f(config);
    f << "[FILES]\n"
      << "model = \"" << kDataDir << "view_" << a << ".txt\"\n"
      << "scene = \"" << kDataDir << "view_" << b << ".txt\"\n"
      << "transformed_model = \"" << transformed << "\"\n"
      << "[GMMREG_OPT]\n"
      << "normalize = 1\n"
      << "level = 4\n"
      << "sigma = [0.5, 0.2, 0.1, 0.05]\n"
      << "max_function_evals = [100, 100, 100, 100]\n";
  }
  EXPECT_EQ(gmmreg_api(config.c_str(), "rigid"), 0) << a << " -> " << b;
  vnl_matrix<double> model = LoadView(a), result;
  EXPECT_GT(gmmreg::LoadMatrixFromTxt(transformed.c_str(), result), 0);
  std::remove(config.c_str());
  std::remove(transformed.c_str());
  if (result.rows() != model.rows()) return {180, 1e9};

  // Ground truth: a -> world -> b.
  const Mat4 T = poses.at(b) * vnl_inverse(poses.at(a));
  Mat3 R_true;
  for (int r = 0; r < 3; ++r)
    for (int c = 0; c < 3; ++c) R_true(r, c) = T(r, c);
  const Mat3 R = FitRotation(model, result);
  const vnl_matrix<double> truth = Apply(T, model);
  double sum_sq = 0;
  for (unsigned i = 0; i < model.rows(); ++i)
    for (int k = 0; k < 3; ++k) sum_sq += std::pow(result(i, k) - truth(i, k), 2);
  return {RotationAngleDegrees(R * R_true.transpose()),
          1000 * std::sqrt(sum_sq / model.rows())};
}

struct Tier {
  int separation;               // degrees between model and scene
  int min_successes;            // out of 15
  double max_success_error;     // degrees, for every successful case
};

class DragonRigidTest : public ::testing::TestWithParam<Tier> {};

TEST_P(DragonRigidTest, RecoversTurntableRotation) {
  const Tier& t = GetParam();
  const auto poses = LoadPoses();
  ASSERT_EQ(poses.size(), 15u);
  int successes = 0;
  double sum_error = 0;
  for (const auto& kv : poses) {
    const int a = kv.first, b = (a + t.separation) % 360;
    Result r = RegisterPair(a, b, poses, "dragon_" + std::to_string(t.separation));
    const bool ok = r.rotation_error < kSuccessDegrees;
    std::printf("  %3d -> %3d: rotation error %7.2f deg, RMS %8.2f mm%s\n", a, b,
                r.rotation_error, r.rms, ok ? "" : "  (failed)");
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
// 96 deg succeeds on none of the 15, so it isn't tested. Thresholds allow one
// fewer success at 48 and 72 deg.
INSTANTIATE_TEST_SUITE_P(
    Separations, DragonRigidTest,
    ::testing::Values(Tier{24, 15, 2.0}, Tier{48, 9, 2.5}, Tier{72, 6, kSuccessDegrees}),
    [](const ::testing::TestParamInfo<Tier>& info) {
      return std::to_string(info.param.separation) + "deg";
    });

// The ground truth itself: the true transform maps view 0 onto view 24
// closely where they overlap, and the angle between them is 24 degrees.
TEST(DragonData, PosesAlignNeighbouringViews) {
  const auto poses = LoadPoses();
  const Mat4 T = poses.at(24) * vnl_inverse(poses.at(0));
  Mat3 R;
  for (int r = 0; r < 3; ++r)
    for (int c = 0; c < 3; ++c) R(r, c) = T(r, c);
  EXPECT_NEAR(RotationAngleDegrees(R), 24.0, 0.5);

  const vnl_matrix<double> a = Apply(T, LoadView(0)), b = LoadView(24);
  int close = 0;
  for (unsigned i = 0; i < a.rows(); ++i) {
    double best = 1e9;
    for (unsigned j = 0; j < b.rows(); ++j) {
      double d2 = 0;
      for (int k = 0; k < 3; ++k) d2 += std::pow(a(i, k) - b(j, k), 2);
      best = std::min(best, d2);
    }
    close += std::sqrt(best) < 0.005;  // within one voxel
  }
  EXPECT_GT(double(close) / a.rows(), 0.6);
}

}  // namespace
