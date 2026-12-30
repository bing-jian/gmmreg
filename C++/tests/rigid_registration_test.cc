#include "gmmreg/rigid_registration.h"

#include <gtest/gtest.h>

#include <cmath>
#include <cstdio>
#include <fstream>
#include <string>
#include <vector>

#include "gmmreg/gmmreg_api.h"
#include "gmmreg/utils/io_utils.h"
#include "gmmreg/utils/json_utils.h"

// ── Registration constants (easy to adjust) ───────────────────────────────────

constexpr int kNormalize = 1;
constexpr double kSigma = 1.0;
constexpr int kMaxFuncEvals = 100;
constexpr double kRmseThreshold = 0.5;  // original-coordinate units

// ── Helpers ───────────────────────────────────────────────────────────────────

namespace {

constexpr double kPi = 3.14159265358979323846;

// Apply 2D rigid: out[i] = pts[i] * R.T + [tx, ty].
// Matches RigidRegistration::PerformTransform with params=[tx, ty, theta].
void ApplyRigidTransform(const gmmreg::PointSet<double>& pts, double tx, double ty, double theta,
                         gmmreg::PointSet<double>* out) {
  double c = std::cos(theta), s = std::sin(theta);
  int m = pts.rows();
  out->resize(m, 2);
  for (int i = 0; i < m; ++i) {
    (*out)(i, 0) = pts(i, 0) * c - pts(i, 1) * s + tx;
    (*out)(i, 1) = pts(i, 0) * s + pts(i, 1) * c + ty;
  }
}

// Per-point RMSE between a flat row-major matrix and a reference.
double ComputeRMSE(const std::vector<double>& flat, const gmmreg::PointSet<double>& ref) {
  int m = ref.rows(), d = ref.cols();
  double sum = 0.0;
  for (int i = 0; i < m; ++i)
    for (int j = 0; j < d; ++j) {
      double e = flat[static_cast<size_t>(i * d + j)] - ref(i, j);
      sum += e * e;
    }
  return std::sqrt(sum / m);
}

// Per-point RMSE between two matrices of the same shape.
double ComputeRMSE(const gmmreg::PointSet<double>& a, const gmmreg::PointSet<double>& b) {
  double sum = 0.0;
  for (int i = 0; i < a.rows(); ++i)
    for (int j = 0; j < a.cols(); ++j) {
      double e = a(i, j) - b(i, j);
      sum += e * e;
    }
  return std::sqrt(sum / a.rows());
}

// ── Parameterized test fixture ─────────────────────────────────────────────────

struct RigidParams {
  double tx, ty, theta;
  const char* name;
};

class RigidRegistrationTest : public ::testing::TestWithParam<RigidParams> {
 protected:
  void SetUp() override {
    const RigidParams& p = GetParam();
    prefix_ = std::string("rigid_") + p.name;
    model_file_ = prefix_ + "_model.txt";
    config_file_ = prefix_ + ".ini";
    transformed_file_ = prefix_ + "_transformed.txt";
    output_file_ = prefix_ + "_output.json";
    final_file_ = prefix_ + "_final.txt";

    ASSERT_GT(gmmreg::LoadMatrixFromTxt("cmu_road_data.txt", scene_), 0)
        << "cmu_road_data.txt not found in working directory";

    ApplyRigidTransform(scene_, p.tx, p.ty, p.theta, &model_);
    gmmreg::SaveMatrixToAsciiFile(model_file_.c_str(), model_);
    WriteConfig();
  }

  void TearDown() override {
    for (const auto& f : {model_file_, config_file_, transformed_file_, output_file_, final_file_})
      std::remove(f.c_str());
  }

  void WriteConfig() {
    std::ofstream f(config_file_);
    f << "[FILES]\n"
      << "model = ./" << model_file_ << "\n"
      << "scene = ./cmu_road_data.txt\n"
      << "transformed_model = ./" << transformed_file_ << "\n"
      << "output_json = ./" << output_file_ << "\n"
      << "final_rigid = ./" << final_file_ << "\n"
      << "\n[GMMREG_OPT]\n"
      << "normalize = " << kNormalize << "\n"
      << "level = 1\n"
      << "sigma = " << kSigma << "\n"
      << "max_function_evals = " << kMaxFuncEvals << "\n";
  }

  std::string prefix_, model_file_, config_file_, transformed_file_, output_file_, final_file_;
  gmmreg::PointSet<double> scene_, model_;
};

}  // namespace

// ── Test ──────────────────────────────────────────────────────────────────────

TEST_P(RigidRegistrationTest, RecoverRigidTransform) {
  ASSERT_EQ(gmmreg_api(config_file_.c_str(), "rigid"), 0)
      << "gmmreg_api failed for " << GetParam().name;

  std::string json = gmmreg::ReadAll(output_file_.c_str());
  ASSERT_FALSE(json.empty()) << "output JSON was not created";

  auto flat = gmmreg::ParseMatrix(json, "transformed_model");
  ASSERT_EQ(static_cast<int>(flat.size()), scene_.rows() * scene_.cols())
      << "transformed_model element count mismatch";

  double rmse = ComputeRMSE(flat, scene_);
  EXPECT_LT(rmse, kRmseThreshold) << "RMSE = " << rmse << " for transform '" << GetParam().name
                                  << "'";
}

INSTANTIATE_TEST_SUITE_P(CleanData2D, RigidRegistrationTest,
                         ::testing::Values(RigidParams{0.5, 0.0, 0.0, "translation_x"},
                                           RigidParams{0.0, 0.5, 0.0, "translation_y"},
                                           RigidParams{0.0, 0.0, kPi / 12.0, "rotation_15deg"},
                                           RigidParams{0.3, 0.2, kPi / 12.0, "combined_small"}),
                         [](const ::testing::TestParamInfo<RigidParams>& info) {
                           return std::string(info.param.name);
                         });

// ── No-config tests: use RunWithData directly ─────────────────────────────────

class RigidRegistrationNoConfigTest : public ::testing::TestWithParam<RigidParams> {
 protected:
  void SetUp() override {
    ASSERT_GT(gmmreg::LoadMatrixFromTxt("cmu_road_data.txt", scene_), 0)
        << "cmu_road_data.txt not found in working directory";
    ApplyRigidTransform(scene_, GetParam().tx, GetParam().ty, GetParam().theta, &model_);
  }
  gmmreg::PointSet<double> scene_, model_;
};

TEST_P(RigidRegistrationNoConfigTest, RecoverRigidTransform) {
  gmmreg::RigidRegistration reg;

  gmmreg::RegistrationInput input;
  input.model = model_;
  input.scene = scene_;
  input.normalize = (kNormalize != 0);
  input.scales = {kSigma};
  input.max_func_evals = {kMaxFuncEvals};
  // init_rigid left empty → identity start

  ASSERT_EQ(reg.RunWithData(input), 0) << "RunWithData failed for " << GetParam().name;

  double rmse = ComputeRMSE(reg.GetTransformedModel(), scene_);
  EXPECT_LT(rmse, kRmseThreshold) << "RMSE = " << rmse << " for transform '" << GetParam().name
                                  << "'";
}

// Verify the Prepare + SetInitParams + RunRegistration split:
// supply a non-identity initial guess close to the true transform.
TEST_P(RigidRegistrationNoConfigTest, RecoverWithExplicitInitParams) {
  const RigidParams& p = GetParam();
  gmmreg::RigidRegistration reg;

  gmmreg::RegistrationInput input;
  input.model = model_;
  input.scene = scene_;
  input.normalize = (kNormalize != 0);
  input.scales = {kSigma};
  input.max_func_evals = {kMaxFuncEvals};
  ASSERT_EQ(reg.Prepare(input), 0);

  // Start the optimizer from a small perturbation of the true answer.
  gmmreg::Vector<double> init(3);
  init[0] = p.tx * 0.8;
  init[1] = p.ty * 0.8;
  init[2] = p.theta * 0.8;
  reg.SetInitParams(init);

  ASSERT_EQ(reg.RunRegistration(), 0);

  double rmse = ComputeRMSE(reg.GetTransformedModel(), scene_);
  EXPECT_LT(rmse, kRmseThreshold) << "RMSE = " << rmse << " for transform '" << p.name << "'";
}

INSTANTIATE_TEST_SUITE_P(CleanData2D, RigidRegistrationNoConfigTest,
                         ::testing::Values(RigidParams{0.5, 0.0, 0.0, "translation_x"},
                                           RigidParams{0.0, 0.5, 0.0, "translation_y"},
                                           RigidParams{0.0, 0.0, kPi / 12.0, "rotation_15deg"},
                                           RigidParams{0.3, 0.2, kPi / 12.0, "combined_small"}),
                         [](const ::testing::TestParamInfo<RigidParams>& info) {
                           return std::string(info.param.name);
                         });

// ── Transform matrix in original coordinates ──────────────────────────────────

// The model is a partial (200 of 277 points), rotated and shifted copy of the
// scene, so model and scene have different centroids and RMS radii. With
// normalize on, GetTransformMatrix must still return the rigid transform in
// original coordinates: it should recover the known transform and map the
// model exactly onto GetTransformedModel().
TEST(RigidRegistrationMatrix, DenormalizedMatrixForPartialOffsetModel) {
  gmmreg::PointSet<double> scene;
  ASSERT_GT(gmmreg::LoadMatrixFromTxt("cmu_road_data.txt", scene), 0);
  const gmmreg::PointSet<double> subset = scene.topRows(200);

  const double theta = 10.0 * kPi / 180.0, tx = 5.0, ty = -3.0;
  gmmreg::PointSet<double> model;
  ApplyRigidTransform(subset, tx, ty, theta, &model);

  gmmreg::RigidRegistration reg;
  gmmreg::RegistrationInput input;
  input.model = model;
  input.scene = scene;
  input.normalize = true;
  input.scales = {0.5, 0.1};
  input.max_func_evals = {100, 100};
  ASSERT_EQ(reg.RunWithData(input), 0);

  gmmreg::PointSet<double> M;
  reg.GetTransformMatrix(&M);
  ASSERT_EQ(M.rows(), 3);
  ASSERT_EQ(M.cols(), 3);

  // 1. The matrix reproduces the registered model exactly.
  const gmmreg::PointSet<double> R = M.topLeftCorner(2, 2);
  gmmreg::PointSet<double> mapped = model * R.transpose();
  for (int i = 0; i < mapped.rows(); ++i)
    for (int d = 0; d < 2; ++d) mapped(i, d) += M(d, 2);
  EXPECT_LT(ComputeRMSE(mapped, reg.GetTransformedModel()), 1e-9);

  // 2. It is rigid (no leftover scale) and inverts the applied transform:
  //    scene = R(-theta) * (model - t).
  const double est_theta = std::atan2(M(1, 0), M(0, 0));
  EXPECT_NEAR(std::hypot(M(0, 0), M(1, 0)), 1.0, 1e-9);
  EXPECT_NEAR(est_theta, -theta, 0.5 * kPi / 180.0);
  const double c = std::cos(theta), s = std::sin(theta);
  const double exp_tx = -(c * tx + s * ty), exp_ty = -(-s * tx + c * ty);
  EXPECT_NEAR(M(0, 2), exp_tx, 0.3);
  EXPECT_NEAR(M(1, 2), exp_ty, 0.3);

  // 3. The registered model lands on the subset it came from.
  EXPECT_LT(ComputeRMSE(reg.GetTransformedModel(), subset), 0.3);
}
