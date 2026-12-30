#include "gmmreg/rigid_cost_function.h"

#include <gtest/gtest.h>

#include <cmath>
#include <memory>

#include "gmmreg/rigid_registration.h"

namespace {

// Small 2-D point sets used across multiple tests.
gmmreg::PointSet<double> MakeModel2D() {
  gmmreg::PointSet<double> m(3, 2);
  m(0, 0) = 0.0;
  m(0, 1) = 0.0;
  m(1, 0) = 1.0;
  m(1, 1) = 0.0;
  m(2, 0) = 0.5;
  m(2, 1) = 1.0;
  return m;
}

gmmreg::PointSet<double> MakeScene2D() {
  gmmreg::PointSet<double> s(4, 2);
  s(0, 0) = 0.1;
  s(0, 1) = 0.1;
  s(1, 0) = 0.9;
  s(1, 1) = 0.1;
  s(2, 0) = 0.5;
  s(2, 1) = 0.9;
  s(3, 0) = 0.5;
  s(3, 1) = 0.5;
  return s;
}

// Fixture: 2-D RigidRegistration loaded with synthetic point sets.
class RigidCostFunction2DTest : public ::testing::Test {
 protected:
  void SetUp() override {
    reg_.SetModelAndScene(MakeModel2D(), MakeScene2D());
    reg_.BuildTrees();
    func_.SetBase(&reg_);
    func_.SetScale(0.5);
  }
  gmmreg::RigidRegistration reg_;
  gmmreg::RigidCostFunction func_;
};

}  // namespace

// ── Eval ─────────────────────────────────────────────────────────────────────

TEST(RigidCostFunctionEval, NegatesEnergyAndGradient) {
  gmmreg::RigidCostFunction func;
  gmmreg::PointSet<double> g(3, 2);
  g(0, 0) = 1.0;
  g(0, 1) = 2.0;
  g(1, 0) = 3.0;
  g(1, 1) = 4.0;
  g(2, 0) = 5.0;
  g(2, 1) = 6.0;

  double result = func.Eval(7.5, &g);
  EXPECT_DOUBLE_EQ(result, -7.5);
  EXPECT_DOUBLE_EQ(g(0, 0), -1.0);
  EXPECT_DOUBLE_EQ(g(1, 1), -4.0);
  EXPECT_DOUBLE_EQ(g(2, 1), -6.0);
}

TEST(RigidCostFunctionEval, ZeroEnergyZeroGradient) {
  gmmreg::RigidCostFunction func;
  gmmreg::PointSet<double> g(2, 2);
  g.setZero();
  EXPECT_DOUBLE_EQ(func.Eval(0.0, &g), 0.0);
  EXPECT_DOUBLE_EQ(g(0, 0), 0.0);
}

// ── Scale ─────────────────────────────────────────────────────────────────────

TEST(RigidCostFunctionScale, GetAfterSet) {
  gmmreg::RigidCostFunction func;
  func.SetScale(1.5);
  EXPECT_DOUBLE_EQ(func.GetScale(), 1.5);
  func.SetScale(0.01);
  EXPECT_DOUBLE_EQ(func.GetScale(), 0.01);
}

// ── SetBase ───────────────────────────────────────────────────────────────────

TEST(RigidCostFunctionSetBase, TwoDimensionalGivesThreeUnknowns) {
  gmmreg::RigidRegistration reg;
  reg.SetModelAndScene(MakeModel2D(), MakeScene2D());
  reg.BuildTrees();

  gmmreg::RigidCostFunction func;
  func.SetBase(&reg);
  EXPECT_EQ(func.get_number_of_unknowns(), 3);
}

TEST(RigidCostFunctionSetBase, ThreeDimensionalGivesSevenUnknowns) {
  gmmreg::PointSet<double> model(3, 3), scene(4, 3);
  model.setZero();
  scene.setZero();

  gmmreg::RigidRegistration reg;
  reg.SetModelAndScene(model, scene);
  reg.BuildTrees();

  gmmreg::RigidCostFunction func;
  func.SetBase(&reg);
  EXPECT_EQ(func.get_number_of_unknowns(), 7);
}

// ── SetModelAndScene ──────────────────────────────────────────────────────────

TEST(BaseSetModelAndScene, DimensionMismatchReturnsError) {
  gmmreg::RigidRegistration reg;
  gmmreg::PointSet<double> model(3, 2), scene(4, 3);  // 2-D vs 3-D
  model.setZero();
  scene.setZero();
  EXPECT_LT(reg.SetModelAndScene(model, scene), 0);
}

TEST(BaseSetModelAndScene, SetsCorrectDimensions) {
  gmmreg::RigidRegistration reg;
  ASSERT_EQ(reg.SetModelAndScene(MakeModel2D(), MakeScene2D()), 0);
  // Verify via RigidCostFunction which reads m_ and d_ from RegistrationBase.
  gmmreg::RigidCostFunction func;
  func.SetBase(&reg);
  EXPECT_EQ(func.get_number_of_unknowns(), 3);
}

// ── f ─────────────────────────────────────────────────────────────────────────

TEST_F(RigidCostFunction2DTest, IdentityReturnsFiniteNegative) {
  gmmreg::Vector<double> x = gmmreg::Vector<double>::Zero(3);
  double val = func_.f(x);
  EXPECT_TRUE(std::isfinite(val));
  // Gauss cross-term > 0; Eval negates it.
  EXPECT_LT(val, 0.0);
}

TEST_F(RigidCostFunction2DTest, LargeTranslationNearZero) {
  gmmreg::Vector<double> x_id = gmmreg::Vector<double>::Zero(3);
  double val_id = func_.f(x_id);

  // Move model 100 units away: cross-term ≈ 0 → f ≈ 0.
  gmmreg::Vector<double> x_far = gmmreg::Vector<double>::Zero(3);
  x_far[0] = 100.0;
  double val_far = func_.f(x_far);

  EXPECT_LT(val_id, val_far);
}

// ── gradf ─────────────────────────────────────────────────────────────────────

TEST_F(RigidCostFunction2DTest, GradientAtIdentityIsFinite) {
  gmmreg::Vector<double> x = gmmreg::Vector<double>::Zero(3);
  func_.f(x);
  gmmreg::Vector<double> g = gmmreg::Vector<double>::Zero(3);
  func_.gradf(x, g);
  for (int i = 0; i < 3; ++i)
    EXPECT_TRUE(std::isfinite(g[i])) << "gradient[" << i << "] is not finite";
}

TEST_F(RigidCostFunction2DTest, MatchesNumericalGradient) {
  gmmreg::Vector<double> x(3);
  x[0] = 0.1;
  x[1] = -0.1;
  x[2] = 0.05;

  // Analytical gradient (gradf uses gradient_ set by the preceding f call).
  func_.f(x);
  gmmreg::Vector<double> ag = gmmreg::Vector<double>::Zero(3);
  func_.gradf(x, ag);

  // Numerical gradient via central differences.
  const double h = 1e-5;
  gmmreg::Vector<double> ng = gmmreg::Vector<double>::Zero(3);
  for (int i = 0; i < 3; ++i) {
    gmmreg::Vector<double> xp = x, xm = x;
    xp[i] += h;
    xm[i] -= h;
    ng[i] = (func_.f(xp) - func_.f(xm)) / (2.0 * h);
  }

  for (int i = 0; i < 3; ++i) EXPECT_NEAR(ag[i], ng[i], 1e-4) << "gradient mismatch at index " << i;
}

// ── Hash grid vs k-d tree switch ──────────────────────────────────────────────────

namespace {

// Deterministic pseudo-random points in the unit square.
gmmreg::PointSet<double> MakeCloud2D(int n, unsigned seed) {
  gmmreg::PointSet<double> pts(n, 2);
  unsigned s = seed;
  for (int i = 0; i < n; ++i)
    for (int d = 0; d < 2; ++d) {
      s = s * 1664525u + 1013904223u;
      pts(i, d) = (s >> 8) / double(1u << 24);
    }
  return pts;
}

}  // namespace

// f() picks the hash grid at a large scale and the k-d tree at a small one,
// re-deciding after each SetScale. Both compute the same cutoff sum (up to
// summation order), within the cutoff error of the exact sum.
TEST(RigidCostFunctionGridSwitch, PicksSumPerScaleAndCostsAgree) {
  const gmmreg::PointSet<double> model = MakeCloud2D(200, 3);
  const gmmreg::PointSet<double> scene = MakeCloud2D(180, 5);
  gmmreg::RigidRegistration reg;
  ASSERT_EQ(reg.SetModelAndScene(model, scene), 0);
  reg.BuildTrees();
  gmmreg::RigidCostFunction func;
  func.SetBase(&reg);
  const gmmreg::Vector<double> identity = gmmreg::Vector<double>::Zero(3);

  auto tree = std::make_unique<gmmreg::NanoflannTree<double>>(scene);
  tree->tree.buildIndex();

  // At 0.01 about 0.3% of pairs are within the cutoff: below the threshold.
  for (double scale : {0.5, 0.01, 0.5}) {
    EXPECT_EQ(gmmreg::UseHashGrid(model, scene, scale), scale > 0.1) << "scale=" << scale;

    gmmreg::PointSet<double> g_exact = gmmreg::PointSet<double>::Zero(200, 2);
    gmmreg::PointSet<double> g_kd = gmmreg::PointSet<double>::Zero(200, 2);
    const double exact = gmmreg::GaussTransform(model, scene, scale, g_exact);
    const double kd = gmmreg::FastGaussTransform(*tree, model, scale, g_kd);

    func.SetScale(scale);
    const double val = func.f(identity);
    // RigidCostFunction::Eval negates the Gauss cross-term.
    EXPECT_NEAR(val, -kd, 1e-12 * std::abs(kd)) << "scale=" << scale;
    EXPECT_NEAR(val, -exact, gmmreg::kDefaultEpsilon) << "scale=" << scale;
  }
}
