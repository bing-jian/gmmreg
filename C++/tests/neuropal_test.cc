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
#include <cmath>
#include <cstdio>
#include <fstream>
#include <limits>
#include <map>
#include <string>
#include <vector>

#include <gtest/gtest.h>
#include <vnl/vnl_matrix.h>

#include "gmmreg_api.h"
#include "utils/io_utils.h"

namespace {

const char* kDataDir = "./neuropal_data/";

// Two pairs from each imaging orientation (DV and LR); pairs within a group
// differ by a small rotation.
const std::vector<std::pair<std::string, std::string>> kPairs = {
    {"sub-38-YAaDV", "sub-64-YAaDV"},
    {"sub-55-YAaDV", "sub-76-YAaDV"},
    {"sub-7-YAaLR", "sub-70-YAaLR"},
    {"sub-62-YAaLR", "sub-70-YAaLR"},
};

struct Worm {
  vnl_matrix<double> points;
  std::vector<std::string> labels;  // "-" for an unlabelled neuron
};

Worm LoadWorm(const std::string& name) {
  Worm w;
  const std::string points = kDataDir + name + ".txt";
  EXPECT_GT(gmmreg::LoadMatrixFromTxt(points.c_str(), w.points), 0) << points;
  std::ifstream in(kDataDir + name + "_labels.txt");
  for (std::string line; std::getline(in, line);) w.labels.push_back(line);
  EXPECT_EQ(w.labels.size(), w.points.rows()) << name;
  return w;
}

struct Score {
  double rms;           // micrometres
  double id_accuracy;   // fraction in [0, 1]
};

// partner[i] is the scene row of model neuron i, or -1 if it has none.
using Partners = std::vector<int>;

// Partners by name: model neurons whose name also appears in the scene.
Partners PartnersByName(const Worm& model, const Worm& scene) {
  std::map<std::string, int> scene_index;
  for (unsigned j = 0; j < scene.labels.size(); ++j)
    if (scene.labels[j] != "-") scene_index[scene.labels[j]] = j;
  Partners partner(model.labels.size(), -1);
  for (unsigned i = 0; i < model.labels.size(); ++i) {
    auto it = scene_index.find(model.labels[i]);
    if (it != scene_index.end()) partner[i] = it->second;
  }
  return partner;
}

// Scores `transformed` (the model's points after registration) against the
// scene points, over the model neurons that have a partner.
Score ScoreRegistration(const vnl_matrix<double>& transformed,
                        const vnl_matrix<double>& scene, const Partners& partner) {
  double sum_sq = 0;
  int matched = 0, correct = 0;
  for (unsigned i = 0; i < partner.size(); ++i) {
    if (partner[i] < 0) continue;
    double best = std::numeric_limits<double>::max();
    int nearest = -1;
    for (unsigned j = 0; j < scene.rows(); ++j) {
      double d2 = 0;
      for (unsigned k = 0; k < 3; ++k) {
        double t = transformed(i, k) - scene(j, k);
        d2 += t * t;
      }
      if (d2 < best) { best = d2; nearest = j; }
      if (int(j) == partner[i]) sum_sq += d2;
    }
    correct += (nearest == partner[i]);
    ++matched;
  }
  return {std::sqrt(sum_sq / matched), double(correct) / matched};
}

// One registration problem: file stems under kDataDir and the true partners.
struct Case {
  std::string name, model, scene;
  vnl_matrix<double> model_points, scene_points;
  Partners partner;
};

std::vector<Case> AcrossWormCases() {
  std::vector<Case> cases;
  for (const auto& pair : kPairs) {
    Worm model = LoadWorm(pair.first), scene = LoadWorm(pair.second);
    cases.push_back({pair.first + " -> " + pair.second, pair.first, pair.second,
                     model.points, scene.points, PartnersByName(model, scene)});
  }
  return cases;
}

// The worms that have a warped copy in warps/.
const std::vector<std::string> kWarpedWorms = {
    "sub-38-YAaDV", "sub-55-YAaDV", "sub-7-YAaLR", "sub-70-YAaLR"};

std::vector<Case> WithinWormCases() {
  std::vector<Case> cases;
  for (const auto& worm : kWarpedWorms) {
    Case c{worm + " -> warped copy", worm, "warps/" + worm + "_warp", {}, {}, {}};
    c.model_points = LoadWorm(worm).points;
    const std::string scene = kDataDir + c.scene + ".txt";
    EXPECT_GT(gmmreg::LoadMatrixFromTxt(scene.c_str(), c.scene_points), 0) << scene;
    std::ifstream in(kDataDir + c.scene + "_truth.txt");
    for (int row; in >> row;) c.partner.push_back(row);
    EXPECT_EQ(c.partner.size(), c.model_points.rows()) << worm;
    cases.push_back(c);
  }
  return cases;
}

// Registration settings shared by all methods: the face test's schedule,
// three levels for the L2/KC methods.
void WriteConfig(const std::string& path, const std::string& model,
                 const std::string& scene, const std::string& transformed) {
  std::ofstream f(path);
  f << "[FILES]\n"
    << "model = \"" << kDataDir << model << ".txt\"\n"
    << "scene = \"" << kDataDir << scene << ".txt\"\n"
    << "transformed_model = \"" << transformed << "\"\n"
    << "[GMMREG_OPT]\n"
    << "normalize = 1\n"
    << "level = 3\n"
    << "sigma = [0.5, 0.1, 0.02]\n"
    << "lambda = [0, 0, 0]\n"
    << "fix_affine = [0, 0, 0]\n"
    << "max_function_evals = [100, 100, 200]\n"
    << "[GMMREG_EM]\n"
    << "normalize = 1\n"
    << "outliers = 1\n"
    << "sigma = 0.5\n"
    << "beta = 1\n"
    << "lambda = 1\n"
    << "anneal = 0.97\n"
    << "tol = 1e-18\n"
    << "emtol = 1e-15\n"
    << "max_iter = 80\n"
    << "max_em_iter = 8\n";
}

struct Expected {
  const char* method;
  double max_rms;          // mean over the cases, micrometres
  double min_id_accuracy;  // mean over the cases
};

// Runs `method` on every case and checks the mean scores against `e`.
void RunAndCheck(const Expected& e, const std::vector<Case>& cases, const char* tag) {
  const std::string prefix = std::string("neuropal_") + tag + "_" + e.method;
  const std::string config = prefix + ".toml";
  const std::string transformed = "./" + prefix + "_transformed.txt";

  double sum_rms = 0, sum_acc = 0;
  for (const Case& c : cases) {
    WriteConfig(config, c.model, c.scene, transformed);
    ASSERT_EQ(gmmreg_api(config.c_str(), e.method), 0) << e.method << " failed on " << c.name;
    vnl_matrix<double> result;
    ASSERT_GT(gmmreg::LoadMatrixFromTxt(transformed.c_str(), result), 0);
    ASSERT_EQ(result.rows(), c.model_points.rows());
    Score s = ScoreRegistration(result, c.scene_points, c.partner);
    std::printf("  %-8s %s: RMS %.2f um, ID accuracy %.1f%%\n", e.method, c.name.c_str(),
                s.rms, 100 * s.id_accuracy);
    sum_rms += s.rms;
    sum_acc += s.id_accuracy;
  }
  std::remove(config.c_str());
  std::remove(transformed.c_str());

  const double rms = sum_rms / cases.size(), acc = sum_acc / cases.size();
  std::printf("  %-8s mean: RMS %.3f um, ID accuracy %.2f%%\n", e.method, rms, 100 * acc);
  EXPECT_LE(rms, e.max_rms) << e.method;
  EXPECT_GE(acc, e.min_id_accuracy) << e.method;
}

class NeuroPalWithinWormTest : public ::testing::TestWithParam<Expected> {};

TEST_P(NeuroPalWithinWormTest, MeetsAccuracyThresholds) {
  RunAndCheck(GetParam(), WithinWormCases(), "within");
}

// Measured means over the 4 warped copies (2026-12-19, identical at 1 and
// 12 threads):
//   rigid 7.09 um 60.6%, tps_l2 1.85 um 98.6%, tps_kc 1.81 um 98.7%,
//   grbf_l2 1.68 um 99.0%, grbf_kc 1.67 um 99.1%, em_tps 0.81 um 99.7%,
//   em_grbf 0.80 um 99.6%.
// Thresholds: RMS + 0.3 um; ID accuracy at least 97% for the non-rigid
// methods, and measured - 3 points for rigid, which can't follow the bend.
// Without registering (centred): 7.08 um and 32%.
INSTANTIATE_TEST_SUITE_P(
    AllMethods, NeuroPalWithinWormTest,
    ::testing::Values(Expected{"rigid", 7.39, 0.576}, Expected{"tps_l2", 2.15, 0.97},
                      Expected{"tps_kc", 2.11, 0.97}, Expected{"grbf_l2", 1.98, 0.97},
                      Expected{"grbf_kc", 1.97, 0.97}, Expected{"em_tps", 1.11, 0.97},
                      Expected{"em_grbf", 1.10, 0.97}),
    [](const ::testing::TestParamInfo<Expected>& info) {
      return std::string(info.param.method);
    });

class NeuroPalAcrossWormsTest : public ::testing::TestWithParam<Expected> {};

TEST_P(NeuroPalAcrossWormsTest, MeetsAccuracyThresholds) {
  RunAndCheck(GetParam(), AcrossWormCases(), "across");
}

// Measured means over kPairs (2026-12-19, identical at 1 and 12 threads),
// plus a margin of 0.3 um RMS and 3 points of ID accuracy:
//   rigid 8.03 um 34.8%, tps_l2 6.59 um 43.4%, tps_kc 6.45 um 44.1%,
//   grbf_l2 6.80 um 37.6%, grbf_kc 6.84 um 40.9%, em_tps 6.41 um 45.7%,
//   em_grbf 6.38 um 45.0%.
// For reference on the same pairs: centring the model on the scene without
// registering gives 8.16 um and 28%; a TPS fitted to the true labels gives
// 5.4 um and 50%.
INSTANTIATE_TEST_SUITE_P(
    AllMethods, NeuroPalAcrossWormsTest,
    ::testing::Values(Expected{"rigid", 8.33, 0.318}, Expected{"tps_l2", 6.89, 0.404},
                      Expected{"tps_kc", 6.75, 0.411}, Expected{"grbf_l2", 7.10, 0.346},
                      Expected{"grbf_kc", 7.14, 0.378}, Expected{"em_tps", 6.71, 0.427},
                      Expected{"em_grbf", 6.68, 0.420}),
    [](const ::testing::TestParamInfo<Expected>& info) {
      return std::string(info.param.method);
    });

// The two scores themselves, on known inputs.
TEST(NeuroPalScore, IdentityOnTheSceneIsPerfect) {
  Worm w = LoadWorm("sub-55-YAaDV");
  Score s = ScoreRegistration(w.points, w.points, PartnersByName(w, w));
  EXPECT_EQ(s.rms, 0.0);
  EXPECT_EQ(s.id_accuracy, 1.0);
}

TEST(NeuroPalScore, ShiftGivesItsLengthAsRms) {
  Worm w = LoadWorm("sub-55-YAaDV");
  vnl_matrix<double> shifted = w.points;
  for (unsigned i = 0; i < shifted.rows(); ++i) shifted(i, 0) += 2.0;
  Score s = ScoreRegistration(shifted, w.points, PartnersByName(w, w));
  EXPECT_NEAR(s.rms, 2.0, 1e-12);
  EXPECT_LT(s.id_accuracy, 1.0);  // some neurons are closer than 2 um apart
}

// The warped copies' truth files point each neuron at a scene row that is
// close to it (the warp moves neurons by 5-10 um RMS) and use every row once.
TEST(NeuroPalScore, WarpTruthIsAPermutation) {
  for (const Case& c : WithinWormCases()) {
    std::vector<int> sorted = c.partner;
    std::sort(sorted.begin(), sorted.end());
    for (unsigned i = 0; i < sorted.size(); ++i) ASSERT_EQ(sorted[i], int(i)) << c.name;
    Score s = ScoreRegistration(c.model_points, c.scene_points, c.partner);
    EXPECT_LT(s.rms, 40.0) << c.name;
  }
}

}  // namespace
