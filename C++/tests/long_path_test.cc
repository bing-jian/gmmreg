// Every method must accept file paths of any length in its config. GRBF and
// the EM methods used to cut the control-point and initial-parameter paths
// at 79 characters, and every other path at 255; the run then failed to read
// its input while gmmreg_api still returned 0.

#include <gtest/gtest.h>
#include <vnl/vnl_matrix.h>

#include <cstdio>
#include <filesystem>
#include <fstream>
#include <string>

#include "gmmreg/gmmreg_api.h"
#include "gmmreg/utils/io_utils.h"

namespace {

namespace fs = std::filesystem;

class LongPathTest : public ::testing::TestWithParam<const char*> {
 protected:
  void SetUp() override {
    // Two folder names of over 120 characters each, so the paths are over
    // 250 characters. The first is per method, so tests can run in parallel.
    dir_ = fs::path(testing::TempDir()) / (std::string(GetParam()) + std::string(120, 'a')) /
           std::string(120, 'b');
    fs::create_directories(dir_);
    for (const char* name : {"fish_X.txt", "fish_Y.txt", "fish_ctrl_pts.txt"})
      fs::copy_file(fs::path("fish_data") / name, dir_ / name,
                    fs::copy_options::overwrite_existing);
    config_ = (dir_ / "config.ini").string();
    std::ofstream f(config_);
    f << "[FILES]\n"
      << "model = " << (dir_ / "fish_X.txt").string() << "\n"
      << "scene = " << (dir_ / "fish_Y.txt").string() << "\n"
      << "ctrl_pts = " << (dir_ / "fish_ctrl_pts.txt").string() << "\n"
      << "transformed_model = " << Out() << "\n"
      << "[GMMREG_OPT]\n"
      << "normalize = 1\nlevel = 1\nsigma = 0.5\nlambda = 0.01\nfix_affine = 0\n"
      << "max_function_evals = 20\n"
      << "[GMMREG_EM]\n"
      << "normalize = 1\noutliers = 1\nsigma = 0.5\nbeta = 1\nlambda = 1\n"
      << "anneal = 0.97\ntol = 1e-5\nemtol = 1e-5\nmax_iter = 10\nmax_em_iter = 2\n";
  }
  void TearDown() override { fs::remove_all(dir_.parent_path()); }

  std::string Out() const { return (dir_ / "transformed_model.txt").string(); }

  fs::path dir_;
  std::string config_;
};

TEST_P(LongPathTest, ReadsAndWritesLongPaths) {
  ASSERT_GT(Out().size(), 250u);
  ASSERT_EQ(gmmreg_api(config_.c_str(), GetParam()), 0) << GetParam();
  vnl_matrix<double> model, out;
  ASSERT_GT(gmmreg::LoadMatrixFromTxt((dir_ / "fish_X.txt").string().c_str(), model), 0);
  ASSERT_GT(gmmreg::LoadMatrixFromTxt(Out().c_str(), out), 0) << "no transformed model";
  EXPECT_EQ(out.rows(), model.rows());
}

INSTANTIATE_TEST_SUITE_P(AllMethods, LongPathTest,
                         ::testing::Values("rigid", "tps_l2", "tps_kc", "grbf_l2", "grbf_kc",
                                           "em_tps", "em_grbf"));

// A config naming a file that doesn't exist must fail, not register.
TEST(MissingInput, ApiReportsFailure) {
  const std::string config = testing::TempDir() + "missing_input.ini";
  std::ofstream(config) << "[FILES]\nmodel = ./no_such_model.txt\nscene = ./fish_data/fish_Y.txt\n"
                        << "[GMMREG_OPT]\nlevel = 1\nsigma = 0.5\nmax_function_evals = 10\n";
  for (const char* method :
       {"rigid", "tps_l2", "tps_kc", "grbf_l2", "grbf_kc", "em_tps", "em_grbf"})
    EXPECT_NE(gmmreg_api(config.c_str(), method), 0) << method;
  std::remove(config.c_str());
}

}  // namespace
