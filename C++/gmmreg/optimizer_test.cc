// The minimizers against vnl's, which wrap the same netlib code: every point
// they evaluate has to be the same to the last bit.
#include "gmmreg/optimizer.h"

#include <gtest/gtest.h>
#include <vnl/algo/vnl_lbfgs.h>
#include <vnl/algo/vnl_lbfgsb.h>
#include <vnl/vnl_cost_function.h>
#include <vnl/vnl_vector.h>

#include <algorithm>
#include <vector>

namespace {

using Vector = gmmreg::Vector<double>;
using VnlVector = vnl_vector<double>;

// The extended Rosenbrock function, with its minimum 0 at (1, ..., 1).
template <typename V>
double Rosenbrock(const V& x) {
  double sum = 0;
  for (int i = 0; i + 1 < int(x.size()); ++i) {
    const double a = x[i + 1] - x[i] * x[i], b = 1 - x[i];
    sum += 100 * a * a + b * b;
  }
  return sum;
}

template <typename V>
void RosenbrockGradient(const V& x, V* g) {
  for (int i = 0; i < int(x.size()); ++i) (*g)[i] = 0;
  for (int i = 0; i + 1 < int(x.size()); ++i) {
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
  double f(const Vector& x) override {
    trace.push_back(x);
    return Rosenbrock(x);
  }
  void gradf(const Vector& x, Vector& g) override {
    RosenbrockGradient(x, &g);
    g *= sign_;
  }
  std::vector<Vector> trace;

 private:
  double sign_;
};

class VnlFunction : public vnl_cost_function {
 public:
  explicit VnlFunction(int n, double gradient_sign = 1)
      : vnl_cost_function(n), sign_(gradient_sign) {}
  double f(const VnlVector& x) override {
    trace.push_back(x);
    return Rosenbrock(x);
  }
  void gradf(const VnlVector& x, VnlVector& g) override {
    RosenbrockGradient(x, &g);
    g *= sign_;
  }
  std::vector<VnlVector> trace;

 private:
  double sign_;
};

template <typename V = Vector>
V Start(int n) {
  V x(n);
  for (int i = 0; i < n; ++i) x[i] = i % 2 == 0 ? -1.2 : 1.0 + 0.01 * i;
  return x;
}

bool Same(const Vector& a, const VnlVector& b) {
  return a.size() == int(b.size()) && std::equal(b.begin(), b.end(), a.data());
}

void ExpectSameTrace(const std::vector<Vector>& actual, const std::vector<VnlVector>& expected) {
  ASSERT_EQ(actual.size(), expected.size());
  for (size_t k = 0; k < actual.size(); ++k) {
    ASSERT_TRUE(Same(actual[k], expected[k])) << "evaluation " << k;
  }
}

class LbfgsTest : public ::testing::TestWithParam<int> {};

TEST_P(LbfgsTest, MatchesVnl) {
  const int n = GetParam();
  for (int max_evals : {5, 20, 2000}) {
    SCOPED_TRACE(max_evals);
    Function func(n);
    VnlFunction vnl_func(n);
    gmmreg::LbfgsMinimizer minimizer(&func);
    vnl_lbfgs expected(vnl_func);
    minimizer.set_max_function_evals(max_evals);
    expected.set_max_function_evals(max_evals);
    Vector x = Start(n);
    VnlVector y = Start<VnlVector>(n);
    const bool converged = minimizer.Minimize(&x);
    EXPECT_EQ(converged, expected.minimize(y));
    EXPECT_EQ(converged, max_evals == 2000);
    EXPECT_EQ(minimizer.reached_max_evals(), !converged);
    EXPECT_TRUE(Same(x, y));
    EXPECT_EQ(minimizer.num_evaluations(), expected.get_num_evaluations());
    EXPECT_EQ(minimizer.num_iterations(), expected.get_num_iterations());
    ExpectSameTrace(func.trace, vnl_func.trace);
  }
}

TEST_P(LbfgsTest, FailedLineSearchMatchesVnl) {
  const int n = GetParam();
  Function func(n, -1);
  VnlFunction vnl_func(n, -1);
  gmmreg::LbfgsMinimizer minimizer(&func);
  vnl_lbfgs expected(vnl_func);
  Vector x = Start(n);
  VnlVector y = Start<VnlVector>(n);
  EXPECT_FALSE(minimizer.Minimize(&x));
  EXPECT_FALSE(expected.minimize(y));
  EXPECT_FALSE(minimizer.reached_max_evals());
  EXPECT_LT(expected.get_failure_code(), 0);
  EXPECT_TRUE(Same(x, y));
  ExpectSameTrace(func.trace, vnl_func.trace);
}

TEST_P(LbfgsTest, LbfgsbMatchesVnl) {
  const int n = GetParam();
  for (double upper : {0.5, 5.0}) {  // the minimum is outside, inside the bounds
    for (int max_evals : {5, 2000}) {
      SCOPED_TRACE(::testing::Message() << "upper " << upper << ", max_evals " << max_evals);
      Function func(n);
      VnlFunction vnl_func(n);
      gmmreg::LbfgsbMinimizer minimizer(&func);
      vnl_lbfgsb expected(vnl_func);
      vnl_vector<long> type(n, 0);
      VnlVector lower_bound(n, 0.0), upper_bound(n, 0.0);
      for (int i = 0; i < n; i += 2) {
        minimizer.SetBounds(i, -1.5, upper);
        type[i] = 2;
        lower_bound[i] = -1.5;
        upper_bound[i] = upper;
      }
      expected.set_bound_selection(type);
      expected.set_lower_bound(lower_bound);
      expected.set_upper_bound(upper_bound);
      minimizer.set_max_function_evals(max_evals);
      expected.set_max_function_evals(max_evals);
      Vector x = Start(n);
      VnlVector y = Start<VnlVector>(n);
      EXPECT_EQ(minimizer.Minimize(&x), expected.minimize(y));
      EXPECT_EQ(minimizer.failed(), expected.get_failure_code() < 0);
      EXPECT_TRUE(Same(x, y));
      EXPECT_EQ(minimizer.num_evaluations(), expected.get_num_evaluations());
      EXPECT_EQ(minimizer.num_iterations(), expected.get_num_iterations());
      ExpectSameTrace(func.trace, vnl_func.trace);
      for (int i = 0; i < n; i += 2) EXPECT_LE(x[i], upper);
    }
  }
}

INSTANTIATE_TEST_SUITE_P(Sizes, LbfgsTest, ::testing::Values(2, 3, 7, 50));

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
