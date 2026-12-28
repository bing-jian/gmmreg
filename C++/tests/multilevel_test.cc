// The L2 and KC methods must go on to the finer levels after a coarse level
// converges. vnl_lbfgs leaves its failure code at ERROR_FAILURE when it
// converges, which used to end the registration there.

#include <gtest/gtest.h>

#include <cstdio>
#include <fstream>
#include <sstream>
#include <string>

#include "gmmreg/gmmreg_api.h"

namespace {

// Registers the fish with the first `levels` of two levels. The first has a
// large sigma, strong regularization and far more evaluations than it needs,
// so it converges. Returns the transformed model as text.
std::string RunFish(const std::string& method, int levels) {
  const std::string stem = "multilevel_" + method;
  const std::string config = stem + ".toml", output = stem + ".txt";
  std::ofstream(config) << "[FILES]\n"
                        << "model = \"./fish_data/fish_X.txt\"\n"
                        << "scene = \"./fish_data/fish_Y.txt\"\n"
                        << "ctrl_pts = \"./fish_data/fish_ctrl_pts.txt\"\n"
                        << "transformed_model = \"" << output << "\"\n"
                        << "[GMMREG_OPT]\n"
                        << "normalize = 1\n"
                        << "level = " << levels << "\n"
                        << "sigma = [1.0, 0.1]\n"
                        << "lambda = [1.0, 0.001]\n"
                        << "fix_affine = [0, 0]\n"
                        << "max_function_evals = [5000, 200]\n";
  const int status = gmmreg_api(config.c_str(), method.c_str());
  std::ostringstream result;
  result << std::ifstream(output).rdbuf();
  std::remove(config.c_str());
  std::remove(output.c_str());
  return status == 0 ? result.str() : "";
}

class MultilevelTest : public ::testing::TestWithParam<const char*> {};

TEST_P(MultilevelTest, RunsFinerLevelAfterConvergence) {
  const std::string coarse = RunFish(GetParam(), 1);
  const std::string both = RunFish(GetParam(), 2);
  ASSERT_FALSE(coarse.empty());
  ASSERT_FALSE(both.empty());
  EXPECT_NE(coarse, both) << "the second level did not run";
}

INSTANTIATE_TEST_SUITE_P(Methods, MultilevelTest,
                         ::testing::Values("tps_l2", "tps_kc", "grbf_l2", "grbf_kc"),
                         [](const auto& info) { return std::string(info.param); });

}  // namespace
