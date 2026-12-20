// Accuracy tests on real non-rigid 3D data with ground truth: neuron positions
// from the NeuroPAL reference worms (testdata/neuropal_data, see its README).
//
// Each case registers one worm's neurons (model) to another worm's (scene).
// Every neuron carries its name, so the true correspondence is known. Two
// scores, averaged over the pairs below:
//   - RMS error: distance from each transformed model neuron to the scene
//     neuron with the same name, in micrometres;
//   - ID accuracy: how often a model neuron's nearest scene neuron after
//     registration is the one with the same name.
// Neurons are about 3 um apart, and even a TPS fitted to the true labels
// leaves about 5-7 um RMS between individuals, so ID accuracy from positions
// alone is limited (about 50% for that fit). The thresholds are this code's results
// with a margin: they catch changes that make registration worse.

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

// Scores `transformed` (the model's points after registration) against the
// scene, over the model neurons whose name also appears in the scene.
Score ScoreRegistration(const vnl_matrix<double>& transformed,
                        const Worm& model, const Worm& scene) {
  std::map<std::string, unsigned> scene_index;
  for (unsigned j = 0; j < scene.labels.size(); ++j)
    if (scene.labels[j] != "-") scene_index[scene.labels[j]] = j;
  double sum_sq = 0;
  int matched = 0, correct = 0;
  for (unsigned i = 0; i < model.labels.size(); ++i) {
    auto it = scene_index.find(model.labels[i]);
    if (it == scene_index.end()) continue;
    double best = std::numeric_limits<double>::max();
    unsigned nearest = 0;
    for (unsigned j = 0; j < scene.points.rows(); ++j) {
      double d2 = 0;
      for (unsigned k = 0; k < 3; ++k) {
        double t = transformed(i, k) - scene.points(j, k);
        d2 += t * t;
      }
      if (d2 < best) { best = d2; nearest = j; }
      if (j == it->second) sum_sq += d2;
    }
    correct += (nearest == it->second);
    ++matched;
  }
  return {std::sqrt(sum_sq / matched), double(correct) / matched};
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
  double max_rms;          // mean over kPairs, micrometres
  double min_id_accuracy;  // mean over kPairs
};

class NeuroPalTest : public ::testing::TestWithParam<Expected> {};

TEST_P(NeuroPalTest, MeetsAccuracyThresholds) {
  const Expected& e = GetParam();
  const std::string prefix = std::string("neuropal_") + e.method;
  const std::string config = prefix + ".toml";
  const std::string transformed = "./" + prefix + "_transformed.txt";

  double sum_rms = 0, sum_acc = 0;
  for (const auto& pair : kPairs) {
    Worm model = LoadWorm(pair.first), scene = LoadWorm(pair.second);
    WriteConfig(config, pair.first, pair.second, transformed);
    ASSERT_EQ(gmmreg_api(config.c_str(), e.method), 0)
        << e.method << " failed on " << pair.first << " -> " << pair.second;
    vnl_matrix<double> result;
    ASSERT_GT(gmmreg::LoadMatrixFromTxt(transformed.c_str(), result), 0);
    ASSERT_EQ(result.rows(), model.points.rows());
    Score s = ScoreRegistration(result, model, scene);
    std::printf("  %-8s %s -> %s: RMS %.2f um, ID accuracy %.1f%%\n", e.method,
                pair.first.c_str(), pair.second.c_str(), s.rms, 100 * s.id_accuracy);
    sum_rms += s.rms;
    sum_acc += s.id_accuracy;
  }
  std::remove(config.c_str());
  std::remove(transformed.c_str());

  const double rms = sum_rms / kPairs.size(), acc = sum_acc / kPairs.size();
  std::printf("  %-8s mean: RMS %.3f um, ID accuracy %.2f%%\n", e.method, rms, 100 * acc);
  EXPECT_LE(rms, e.max_rms) << e.method;
  EXPECT_GE(acc, e.min_id_accuracy) << e.method;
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
    AllMethods, NeuroPalTest,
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
  Score s = ScoreRegistration(w.points, w, w);
  EXPECT_EQ(s.rms, 0.0);
  EXPECT_EQ(s.id_accuracy, 1.0);
}

TEST(NeuroPalScore, ShiftGivesItsLengthAsRms) {
  Worm w = LoadWorm("sub-55-YAaDV");
  vnl_matrix<double> shifted = w.points;
  for (unsigned i = 0; i < shifted.rows(); ++i) shifted(i, 0) += 2.0;
  Score s = ScoreRegistration(shifted, w, w);
  EXPECT_NEAR(s.rms, 2.0, 1e-12);
  EXPECT_LT(s.id_accuracy, 1.0);  // some neurons are closer than 2 um apart
}

}  // namespace
