#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <string>

#include "gmmreg/gmmreg_api.h"
#include "gmmreg/utils/io_utils.h"
#include "gmmreg/utils/json_utils.h"

namespace gmmreg {
namespace {

// The kernel weights ("params") solve a nearly singular system when the kernel
// is wide for the shape, as in the fish_partial and face configs: rounding then
// changes them completely, but not the transformed points. Those tests compare
// the points only.

// ── fish_full (2-D) ───────────────────────────────────────────────────────────

class EmGrbfFishTest : public ::testing::Test {
 protected:
  void TearDown() override {
    std::remove("output.json");
    std::remove("transformed_model.txt");
    std::remove("final_params.txt");
  }
};

TEST_F(EmGrbfFishTest, OutputMatchesExpected) {
  ASSERT_EQ(gmmreg_api("fish_full.ini", "em_grbf"), 0)
      << "gmmreg_api returned non-zero for fish em_grbf";

  std::string actual = ReadAll("output.json");
  std::string expected = ReadAll("expected_output/fish_full/em_grbf.json");
  ASSERT_FALSE(actual.empty()) << "output.json was not created";
  ASSERT_FALSE(expected.empty()) << "expected_output/fish_full/em_grbf.json not found";

  auto ap = ParseFlatArray(actual, "params");
  auto ep = ParseFlatArray(expected, "params");
  ASSERT_EQ(ap.size(), ep.size()) << "params array length mismatch";
  for (size_t i = 0; i < ep.size(); ++i)
    EXPECT_NEAR(ap[i], ep[i], 1e-2) << "params[" << i << "] mismatch";

  auto am = ParseMatrix(actual, "transformed_model");
  auto em = ParseMatrix(expected, "transformed_model");
  ASSERT_EQ(am.size(), em.size()) << "transformed_model element count mismatch";
  for (size_t i = 0; i < em.size(); ++i)
    EXPECT_NEAR(am[i], em[i], 8.0e-4) << "transformed_model flat index " << i << " mismatch";
}

// ── fish_partial (2-D) ───────────────────────────────────────────────────────

class EmGrbfFishPartialTest : public ::testing::Test {
 protected:
  void TearDown() override {
    std::remove("output.json");
    std::remove("transformed_model.txt");
    std::remove("final_params.txt");
  }
};

// Stops after 50 values of sigma instead of the config's 200: by then sigma is
// far below the point spacing, and the result starts to depend on rounding
// (changing the inputs by 1 part in 10^12 moves the points by less than 1e-4
// after 50 steps, and by 0.2 after 200).
TEST_F(EmGrbfFishPartialTest, OutputMatchesExpected) {
  std::string config = ReadAll("fish_partial.ini");
  const std::string key = "max_iter = 200";
  const size_t pos = config.find(key);
  ASSERT_NE(pos, std::string::npos) << "fish_partial.ini has no '" << key << "'";
  config.replace(pos, key.size(), "max_iter = 50");
  const char* short_config = "fish_partial_50_steps.ini";
  {
    std::ofstream out(short_config);
    out << config;
  }
  const int status = gmmreg_api(short_config, "em_grbf");
  std::remove(short_config);
  ASSERT_EQ(status, 0) << "gmmreg_api returned non-zero for fish_partial em_grbf";

  std::string actual = ReadAll("output.json");
  std::string expected = ReadAll("expected_output/fish_partial/em_grbf.json");
  ASSERT_FALSE(actual.empty()) << "output.json was not created";
  ASSERT_FALSE(expected.empty()) << "expected_output/fish_partial/em_grbf.json not found";

  // Only the points: the weights are not well determined (see the top).
  auto am = ParseMatrix(actual, "transformed_model");
  auto em = ParseMatrix(expected, "transformed_model");
  ASSERT_EQ(am.size(), em.size()) << "transformed_model element count mismatch";
  for (size_t i = 0; i < em.size(); ++i)
    EXPECT_NEAR(am[i], em[i], 8.0e-4) << "transformed_model flat index " << i << " mismatch";
}

// Annealing drives sigma down until some scene point (the tail, which the
// model lacks) is out of reach of every model point, and the E-step has no
// answer. The registration used to carry on with P = 0, which made the GRBF
// M-step return W = 0 and threw the whole deformation away.
TEST_F(EmGrbfFishPartialTest, KeepsDeformationWhenEStepDegenerates) {
  ASSERT_EQ(gmmreg_api("fish_partial.ini", "em_grbf"), 0);
  auto params = ParseFlatArray(ReadAll("output.json"), "params");
  ASSERT_FALSE(params.empty());
  double max_abs = 0;
  for (double p : params) max_abs = std::max(max_abs, std::fabs(p));
  EXPECT_GT(max_abs, 1.0) << "the GRBF weights collapsed to zero";
}

// ── face (3-D) ────────────────────────────────────────────────────────────────

class EmGrbfFaceTest : public ::testing::Test {
 protected:
  void TearDown() override {
    std::remove("output.json");
    std::remove("transformed_model.txt");
    std::remove("final_params.txt");
  }
};

TEST_F(EmGrbfFaceTest, OutputMatchesExpected) {
  ASSERT_EQ(gmmreg_api("face.ini", "em_grbf"), 0)
      << "gmmreg_api returned non-zero for face em_grbf";

  std::string actual = ReadAll("output.json");
  std::string expected = ReadAll("expected_output/face/em_grbf.json");
  ASSERT_FALSE(actual.empty()) << "output.json was not created";
  ASSERT_FALSE(expected.empty()) << "expected_output/face/em_grbf.json not found";

  // Only the points: the weights are not well determined (see the top).
  auto am = ParseMatrix(actual, "transformed_model");
  auto em = ParseMatrix(expected, "transformed_model");
  ASSERT_EQ(am.size(), em.size()) << "transformed_model element count mismatch";
  for (size_t i = 0; i < em.size(); ++i)
    EXPECT_NEAR(am[i], em[i], 5.0e-3) << "transformed_model flat index " << i << " mismatch";
}

}  // namespace
}  // namespace gmmreg
