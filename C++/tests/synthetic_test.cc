// Accuracy tests on synthetic non-rigid cases with ground truth: the fish (2D)
// and face (3D) under known random smooth warps, each with one degradation
// of the scene (testdata/synthetic_data, see its README):
//   clean, noise, outliers (50% extra points), missing (a quarter removed).
//
// Scores, over model points that have a partner in the scene:
//   - RMS error from each transformed model point to its partner, as a
//     percentage of the model's scale (RMS distance from its centroid);
//   - ID accuracy: how often a point's nearest scene point is its partner.
//
// The thresholds are this code's results with a margin: they catch changes
// that make registration worse.

#include <gtest/gtest.h>

#include <cstdio>
#include <string>
#include <utility>
#include <vector>

#include "gmmreg/cuda/gauss_transform_cuda.h"
#include "golden/golden_cases.h"

namespace {

using gmmreg::golden::Case;

constexpr char kDataDir[] = ".";  // tests run in C++/testdata

struct Limits {
  double max_rms;          // % of scale
  double min_id_accuracy;  // fraction
};

using Param = std::pair<const char*, Limits>;

// Runs the method on all 8 cases and checks the mean scores.
void ExpectMeetsThresholds(const char* method, const Limits& limits, bool single_precision,
                           bool gpu = false) {
  const std::vector<Case> cases = gmmreg::golden::SyntheticCases(kDataDir);
  ASSERT_EQ(cases.size(), 8u);
  double sum_rms = 0, sum_acc = 0;
  for (const Case& c : cases) {
    const auto r = gmmreg::golden::RunCase(c, method, std::string("synthetic_") + method,
                                           single_precision, gpu);
    ASSERT_TRUE(r.ok) << method << " failed on " << c.name;
    std::printf("  %-8s %-14s RMS %6.2f%%, ID accuracy %5.1f%%\n", method, c.name.c_str(),
                r.score.rms, 100 * r.score.id_accuracy);
    sum_rms += r.score.rms;
    sum_acc += r.score.id_accuracy;
  }
  const double rms = sum_rms / cases.size(), acc = sum_acc / cases.size();
  std::printf("  %-8s mean: RMS %.2f%% of scale, ID accuracy %.1f%%\n", method, rms, 100 * acc);
  EXPECT_LE(rms, limits.max_rms) << method;
  EXPECT_GE(acc, limits.min_id_accuracy) << method;
}

std::string ParamName(const ::testing::TestParamInfo<Param>& info) {
  return std::string(info.param.first);
}

class SyntheticTest : public ::testing::TestWithParam<Param> {};

TEST_P(SyntheticTest, MeetsAccuracyThresholds) {
  ExpectMeetsThresholds(GetParam().first, GetParam().second, false);
}

// With single_precision = 1 (the hash grid in float at all levels but the
// last), the direct methods must meet the same thresholds (grbf_l2 looser,
// see below). The EM methods
// do not use the hash grid.
class SyntheticSinglePrecisionTest : public ::testing::TestWithParam<Param> {};

TEST_P(SyntheticSinglePrecisionTest, MeetsAccuracyThresholds) {
  ExpectMeetsThresholds(GetParam().first, GetParam().second, true);
}

// Measured means over the 8 cases (2026-12-20, identical at 1 and 12
// threads), RMS in % of scale and ID accuracy:
//   rigid 16.97 39.1%, tps_l2 2.52 93.6%, tps_kc 2.60 92.9%,
//   grbf_l2 9.60 88.0%, grbf_kc 9.19 88.7%, em_tps 4.71 89.6%,
//   em_grbf 8.19 82.7%.
// Thresholds: RMS + 0.5, ID accuracy - 3 points. The means include single
// failures: em_grbf on the face with outliers (RMS 30%), and the GRBF
// methods on the face with a missing part (RMS 33-34%).
INSTANTIATE_TEST_SUITE_P(AllMethods, SyntheticTest,
                         ::testing::Values(std::make_pair("rigid", Limits{17.47, 0.361}),
                                           std::make_pair("tps_l2", Limits{3.03, 0.905}),
                                           std::make_pair("tps_kc", Limits{3.10, 0.899}),
                                           std::make_pair("grbf_l2", Limits{10.10, 0.850}),
                                           std::make_pair("grbf_kc", Limits{9.69, 0.857}),
                                           std::make_pair("em_tps", Limits{5.21, 0.866}),
                                           std::make_pair("em_grbf", Limits{8.69, 0.797})),
                         ParamName);

// Single precision uses the same thresholds except grbf_l2, whose mean
// measured 11.04 / 88.1% (2026-12-21, -fno-finite-math-only build, identical
// at 1 and 12 threads); the face with a missing part alone is at 45% RMS.
// The others measured rigid 16.97 39.1%, tps_l2 2.09 94.9%,
// tps_kc 2.15 94.5%, grbf_kc 8.49 89.6%.
INSTANTIATE_TEST_SUITE_P(DirectMethods, SyntheticSinglePrecisionTest,
                         ::testing::Values(std::make_pair("rigid", Limits{17.47, 0.361}),
                                           std::make_pair("tps_l2", Limits{3.03, 0.905}),
                                           std::make_pair("tps_kc", Limits{3.10, 0.899}),
                                           std::make_pair("grbf_l2", Limits{11.54, 0.850}),
                                           std::make_pair("grbf_kc", Limits{9.69, 0.857})),
                         ParamName);

// With gpu = 1 (the GPU, in single precision, at all levels but the last),
// the direct methods must meet the single-precision thresholds. Skipped
// without a CUDA build and a GPU.
class SyntheticGpuTest : public ::testing::TestWithParam<Param> {};

TEST_P(SyntheticGpuTest, MeetsAccuracyThresholds) {
  if (!gmmreg::CudaGaussTransformAvailable()) {
    GTEST_SKIP() << "no CUDA path in this build, or no CUDA device";
  }
  ExpectMeetsThresholds(GetParam().first, GetParam().second, false, true);
}

// The GPU uses the single-precision thresholds except grbf_kc, whose mean
// measured 9.85 / 88.6% (2026-12-23, RTX 2080 Ti): the face with a missing
// part, a failure on the CPU too (33% RMS), is at 40%; the other cases are
// within 0.3 points of the CPU. The others measured rigid 16.97 39.1%,
// tps_l2 2.14 94.9%, tps_kc 2.50 93.2%, grbf_l2 9.91 88.2%.
INSTANTIATE_TEST_SUITE_P(DirectMethods, SyntheticGpuTest,
                         ::testing::Values(std::make_pair("rigid", Limits{17.47, 0.361}),
                                           std::make_pair("tps_l2", Limits{3.03, 0.905}),
                                           std::make_pair("tps_kc", Limits{3.10, 0.899}),
                                           std::make_pair("grbf_l2", Limits{11.54, 0.850}),
                                           std::make_pair("grbf_kc", Limits{10.35, 0.856})),
                         ParamName);

// Without a GPU path, gpu = 1 falls back to the CPU and changes nothing.
TEST(SyntheticGpuFallback, SameResultWithoutGpu) {
  if (gmmreg::CudaGaussTransformAvailable()) {
    GTEST_SKIP() << "a GPU is available; SyntheticGpuTest covers it";
  }
  const std::vector<Case> cases = gmmreg::golden::SyntheticCases(kDataDir);
  ASSERT_FALSE(cases.empty());
  for (const char* method : {"rigid", "tps_kc", "grbf_l2"}) {
    const auto r0 = gmmreg::golden::RunCase(cases[0], method, "synthetic_gpu0");
    const auto r1 = gmmreg::golden::RunCase(cases[0], method, "synthetic_gpu1", false, true);
    ASSERT_TRUE(r0.ok && r1.ok) << method;
    EXPECT_EQ(r0.score.rms, r1.score.rms) << method;
    EXPECT_EQ(r0.score.id_accuracy, r1.score.id_accuracy) << method;
  }
}

TEST(SyntheticData, TruthIsConsistent) {
  for (const Case& c : gmmreg::golden::SyntheticCases(kDataDir)) {
    ASSERT_EQ(c.partner.size(), c.model.rows()) << c.name;
    std::vector<bool> used(c.scene.rows(), false);
    int with_partner = 0;
    for (int row : c.partner) {
      if (row < 0) continue;
      ASSERT_LT(row, int(c.scene.rows())) << c.name;
      EXPECT_FALSE(used[row]) << c.name << ": scene row " << row << " used twice";
      used[row] = true;
      ++with_partner;
    }
    // Every model point has a partner except in the "missing" cases.
    if (c.name.find("missing") == std::string::npos)
      EXPECT_EQ(with_partner, int(c.model.rows())) << c.name;
    else
      EXPECT_EQ(with_partner, int(c.model.rows()) - int(c.model.rows()) / 4) << c.name;
  }
}

}  // namespace
