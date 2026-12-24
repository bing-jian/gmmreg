// Accuracy tests on real non-rigid 3D data with ground truth: neuron positions
// from the NeuroPAL reference worms (testdata/neuropal_data, see its README).
// Two kinds of case, each scored by:
//   - RMS error: distance from each transformed model neuron to its true
//     partner in the scene, in micrometres;
//   - ID accuracy: how often a model neuron's nearest scene neuron after
//     registration is its true partner.
//
// Within a worm (tracking): a worm's neurons registered to a copy of
// themselves under a known smooth warp (warps/, made by make_warps.py). The
// deformation is smooth, so a working method finds almost every neuron.
//
// Across worms (identification): one worm's neurons registered to another's,
// with partners known by name. Neurons are about 3 um apart, and even a TPS
// fitted to the true labels leaves about 5-7 um RMS between individuals, so
// ID accuracy from positions alone is limited (about 50% for that fit).
//
// The thresholds are this code's results with a margin: they catch changes
// that make registration worse.

#include <algorithm>
#include <cstdio>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "golden/golden_cases.h"

namespace {

using gmmreg::golden::Case;
using gmmreg::golden::Score;

constexpr char kDataDir[] = ".";  // tests run in C++/testdata

struct Expected {
  const char* method;
  double max_rms;          // mean over the cases, micrometres
  double min_id_accuracy;  // mean over the cases
};

// Runs `method` on every case and checks the mean scores against `e`.
void RunAndCheck(const Expected& e, const std::vector<Case>& cases, const char* tag) {
  const std::string prefix = std::string("neuropal_") + tag + "_" + e.method;
  double sum_rms = 0, sum_acc = 0;
  for (const Case& c : cases) {
    const auto r = gmmreg::golden::RunCase(c, e.method, prefix);
    ASSERT_TRUE(r.ok) << e.method << " failed on " << c.name;
    std::printf("  %-8s %s: RMS %.2f um, ID accuracy %.1f%%\n", e.method, c.name.c_str(),
                r.score.rms, 100 * r.score.id_accuracy);
    sum_rms += r.score.rms;
    sum_acc += r.score.id_accuracy;
  }
  const double rms = sum_rms / cases.size(), acc = sum_acc / cases.size();
  std::printf("  %-8s mean: RMS %.3f um, ID accuracy %.2f%%\n", e.method, rms, 100 * acc);
  EXPECT_LE(rms, e.max_rms) << e.method;
  EXPECT_GE(acc, e.min_id_accuracy) << e.method;
}

class NeuroPalWithinWormTest : public ::testing::TestWithParam<Expected> {};

TEST_P(NeuroPalWithinWormTest, MeetsAccuracyThresholds) {
  RunAndCheck(GetParam(), gmmreg::golden::NeuroPalWithinWormCases(kDataDir), "within");
}

// Measured means over the 4 warped copies (2026-12-20, identical at 1 and
// 12 threads):
//   rigid 6.82 um 61.2%, tps_l2 0.96 um 99.0%, tps_kc 0.80 um 99.1%,
//   grbf_l2 1.11 um 99.5%, grbf_kc 1.07 um 99.5%, em_tps 0.81 um 99.7%,
//   em_grbf 0.80 um 99.6%.
// Thresholds: RMS + 0.3 um; ID accuracy at least 97% for the non-rigid
// methods, and measured - 3 points for rigid, which can't follow the bend.
// Without registering (centred): 7.08 um and 32%.
INSTANTIATE_TEST_SUITE_P(
    AllMethods, NeuroPalWithinWormTest,
    ::testing::Values(Expected{"rigid", 7.12, 0.582}, Expected{"tps_l2", 1.27, 0.97},
                      Expected{"tps_kc", 1.11, 0.97}, Expected{"grbf_l2", 1.41, 0.97},
                      Expected{"grbf_kc", 1.37, 0.97}, Expected{"em_tps", 1.11, 0.97},
                      Expected{"em_grbf", 1.10, 0.97}),
    [](const ::testing::TestParamInfo<Expected>& info) {
      return std::string(info.param.method);
    });

class NeuroPalAcrossWormsTest : public ::testing::TestWithParam<Expected> {};

TEST_P(NeuroPalAcrossWormsTest, MeetsAccuracyThresholds) {
  RunAndCheck(GetParam(),
              gmmreg::golden::NeuroPalAcrossWormCases(kDataDir,
                                                      gmmreg::golden::NeuroPalTestPairs()),
              "across");
}

// Measured means over the 4 test pairs, NeuroPalTestPairs() (2026-12-20,
// identical at 1 and 12 threads),
// plus a margin of 0.3 um RMS and 3 points of ID accuracy:
//   rigid 8.14 um 35.5%, tps_l2 6.46 um 44.8%, tps_kc 6.68 um 43.2%,
//   grbf_l2 6.78 um 41.4%, grbf_kc 6.90 um 39.8%, em_tps 6.41 um 45.7%,
//   em_grbf 6.38 um 45.0%.
// grbf_l2 measured 6.89 um 38.1% after the build switched to
// -fno-finite-math-only (2026-12-21); its limits follow that measurement.
// For reference on the same pairs: centring the model on the scene without
// registering gives 8.16 um and 28%; a TPS fitted to the true labels gives
// 5.4 um and 50%.
INSTANTIATE_TEST_SUITE_P(
    AllMethods, NeuroPalAcrossWormsTest,
    ::testing::Values(Expected{"rigid", 8.44, 0.325}, Expected{"tps_l2", 6.76, 0.417},
                      Expected{"tps_kc", 6.98, 0.401}, Expected{"grbf_l2", 7.19, 0.351},
                      Expected{"grbf_kc", 7.20, 0.368}, Expected{"em_tps", 6.71, 0.427},
                      Expected{"em_grbf", 6.68, 0.420}),
    [](const ::testing::TestParamInfo<Expected>& info) {
      return std::string(info.param.method);
    });

// The two scores themselves, on known inputs: a worm against itself.
Case SelfCase() {
  return gmmreg::golden::NeuroPalAcrossWormCases(kDataDir, {{"sub-55-YAaDV", "sub-55-YAaDV"}})[0];
}

TEST(NeuroPalScore, IdentityOnTheSceneIsPerfect) {
  const Case c = SelfCase();
  Score s = gmmreg::golden::ScoreRegistration(c.model, c);
  EXPECT_EQ(s.rms, 0.0);
  EXPECT_EQ(s.id_accuracy, 1.0);
}

TEST(NeuroPalScore, ShiftGivesItsLengthAsRms) {
  const Case c = SelfCase();
  vnl_matrix<double> shifted = c.model;
  for (unsigned i = 0; i < shifted.rows(); ++i) shifted(i, 0) += 2.0;
  Score s = gmmreg::golden::ScoreRegistration(shifted, c);
  EXPECT_NEAR(s.rms, 2.0, 1e-12);
  EXPECT_LT(s.id_accuracy, 1.0);  // some neurons are closer than 2 um apart
}

// The warped copies' truth files point each neuron at a scene row that is
// close to it (the warp moves neurons by 5-10 um RMS) and use every row once.
TEST(NeuroPalScore, WarpTruthIsAPermutation) {
  for (const Case& c : gmmreg::golden::NeuroPalWithinWormCases(kDataDir)) {
    std::vector<int> sorted = c.partner;
    std::sort(sorted.begin(), sorted.end());
    for (unsigned i = 0; i < sorted.size(); ++i) ASSERT_EQ(sorted[i], int(i)) << c.name;
    Score s = gmmreg::golden::ScoreRegistration(c.model, c);
    EXPECT_LT(s.rms, 40.0) << c.name;
  }
}

}  // namespace
