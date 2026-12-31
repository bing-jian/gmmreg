#include "gmmreg/optimizer.h"

#include <gtest/gtest.h>

namespace {

using Vector = gmmreg::Vector<double>;

// The extended Rosenbrock function, with its minimum 0 at (1, ..., 1).
double Rosenbrock(const Vector& x) {
  double sum = 0;
  for (int i = 0; i + 1 < x.size(); ++i) {
    const double a = x[i + 1] - x[i] * x[i], b = 1 - x[i];
    sum += 100 * a * a + b * b;
  }
  return sum;
}

void RosenbrockGradient(const Vector& x, Vector* g) {
  g->setZero(x.size());
  for (int i = 0; i + 1 < x.size(); ++i) {
    const double a = x[i + 1] - x[i] * x[i];
    (*g)[i] += -400 * a * x[i] - 2 * (1 - x[i]);
    (*g)[i + 1] += 200 * a;
  }
}

// gradient_sign = -1 gives a wrong gradient, which makes the line search fail.
class Function : public gmmreg::CostFunction {
 public:
  explicit Function(int n, double gradient_sign = 1) : sign_(gradient_sign) {
    set_number_of_unknowns(n);
  }
  double f(const Vector& x) override { return Rosenbrock(x); }
  void gradf(const Vector& x, Vector& g) override {
    RosenbrockGradient(x, &g);
    g *= sign_;
  }

 private:
  double sign_;
};

Vector Start(int n) {
  Vector x(n);
  for (int i = 0; i < n; ++i) x[i] = i % 2 == 0 ? -1.2 : 1.0 + 0.01 * i;
  return x;
}

// Where VXL's vnl_lbfgs and vnl_lbfgsb, which earlier versions used, stop after
// 20 evaluations from Start(n).
struct Expected {
  int n;
  double lbfgs_f, lbfgs_first, lbfgs_last;  // function value, first and last coordinates
  // The same with every other coordinate, from the first, in [-1.5, 0.5].
  int lbfgsb_iterations;
  double lbfgsb_f, lbfgsb_first, lbfgsb_last;
};

void PrintTo(const Expected& e, std::ostream* os) { *os << "n = " << e.n; }

class LbfgsTest : public ::testing::TestWithParam<Expected> {};

TEST_P(LbfgsTest, LbfgsTakesTheSameStepsAsVnl) {
  const Expected& e = GetParam();
  Function func(e.n);
  gmmreg::LbfgsMinimizer minimizer(&func);
  minimizer.set_max_function_evals(20);
  Vector x = Start(e.n);
  EXPECT_FALSE(minimizer.Minimize(&x));
  EXPECT_TRUE(minimizer.reached_max_evals());
  EXPECT_EQ(minimizer.num_evaluations(), 21);
  EXPECT_NEAR(Rosenbrock(x), e.lbfgs_f, 1e-9 * e.lbfgs_f);
  EXPECT_NEAR(x[0], e.lbfgs_first, 1e-9);
  EXPECT_NEAR(x[e.n - 1], e.lbfgs_last, 1e-9);
}

TEST_P(LbfgsTest, LbfgsbTakesTheSameStepsAsVnl) {
  const Expected& e = GetParam();
  Function func(e.n);
  gmmreg::LbfgsbMinimizer minimizer(&func);
  for (int i = 0; i < e.n; i += 2) minimizer.SetBounds(i, -1.5, 0.5);
  minimizer.set_max_function_evals(20);
  Vector x = Start(e.n);
  minimizer.Minimize(&x);
  EXPECT_FALSE(minimizer.failed());
  EXPECT_EQ(minimizer.num_evaluations(), 21);
  EXPECT_EQ(minimizer.num_iterations(), e.lbfgsb_iterations);
  EXPECT_NEAR(Rosenbrock(x), e.lbfgsb_f, 1e-9 * e.lbfgsb_f);
  EXPECT_NEAR(x[0], e.lbfgsb_first, 1e-9);
  EXPECT_NEAR(x[e.n - 1], e.lbfgsb_last, 1e-9);
  for (int i = 0; i < e.n; i += 2) EXPECT_LE(x[i], 0.5);
}

TEST_P(LbfgsTest, ReportsAFailedLineSearch) {
  const int n = GetParam().n;
  Function func(n, -1);
  gmmreg::LbfgsMinimizer minimizer(&func);
  Vector x = Start(n);
  EXPECT_FALSE(minimizer.Minimize(&x));
  EXPECT_FALSE(minimizer.reached_max_evals());
}

INSTANTIATE_TEST_SUITE_P(
    Sizes, LbfgsTest,
    ::testing::Values(Expected{2, 1.3002653995429905, -0.092924830266898961, -0.023888923240121193,
                               11, 1.0761496173743386, 0.012888377198034151, -0.031733773981205617},
                      Expected{3, 1.178229609718124, 0.36972707830360296, 0.031191705389218852, 16,
                               1.4735591789018516, 0.5, -0.0005016420113158537},
                      Expected{7, 6.107278275423349, -0.063221341015724394, 0.0068662140275935306,
                               15, 6.0289781618697607, 0.022275560779329226, 0.0045000305046028668},
                      Expected{50, 49.114266036509072, -0.27152223767860045, -0.017485057650842323,
                               18, 48.958540832269861, -0.19677802098291386,
                               -0.018839515043702539}));

TEST(OptimizerTest, FindsTheMinimum) {
  Function func(4);
  Vector x = Start(4), y = Start(4);
  EXPECT_TRUE(gmmreg::LbfgsMinimizer(&func).Minimize(&x));
  EXPECT_TRUE(gmmreg::LbfgsbMinimizer(&func).Minimize(&y));
  for (int i = 0; i < 4; ++i) {
    EXPECT_NEAR(x[i], 1, 1e-4);
    EXPECT_NEAR(y[i], 1, 1e-4);
  }
}

// lower > upper: L-BFGS-B reports an error, and x is unchanged.
TEST(OptimizerTest, LbfgsbReportsInvalidBounds) {
  Function func(2);
  gmmreg::LbfgsbMinimizer minimizer(&func);
  minimizer.SetBounds(0, 1, -1);
  Vector x = Start(2);
  EXPECT_FALSE(minimizer.Minimize(&x));
  EXPECT_TRUE(minimizer.failed());
  EXPECT_TRUE(x == Start(2));
}

}  // namespace
