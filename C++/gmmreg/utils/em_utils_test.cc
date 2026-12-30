#include "gmmreg/utils/em_utils.h"

#include <gtest/gtest.h>

#include <cmath>

namespace gmmreg {
namespace {

// ── Column normalisation ─────────────────────────────────────────────────────

// Without outliers each column of P must sum exactly to 1.
TEST(ComputeP, ColumnSumsToOneNoOutliers) {
  PointSet<double> x(3, 2), y(2, 2);
  x(0, 0) = 0.0;
  x(0, 1) = 0.0;
  x(1, 0) = 1.0;
  x(1, 1) = 0.0;
  x(2, 0) = 0.5;
  x(2, 1) = 0.5;
  y(0, 0) = 0.2;
  y(0, 1) = 0.3;
  y(1, 0) = 0.8;
  y(1, 1) = 0.7;
  PointSet<double> P = PointSet<double>::Zero(3, 2);
  double E = 0.0;

  ComputeP(x, y, P, E, 1.0, 0);

  for (int j = 0; j < 2; ++j) {
    double col_sum = 0.0;
    for (int i = 0; i < 3; ++i) col_sum += P(i, j);
    EXPECT_NEAR(col_sum, 1.0, 1e-10) << "Column " << j << " does not sum to 1";
  }
}

// With outliers the outlier term is added to each column denominator, so
// each column sum must be strictly less than 1.
TEST(ComputeP, ColumnSumsLessThanOneWithOutliers) {
  PointSet<double> x(3, 2), y(2, 2);
  x(0, 0) = 0.0;
  x(0, 1) = 0.0;
  x(1, 0) = 1.0;
  x(1, 1) = 0.0;
  x(2, 0) = 0.5;
  x(2, 1) = 0.5;
  y(0, 0) = 0.2;
  y(0, 1) = 0.3;
  y(1, 0) = 0.8;
  y(1, 1) = 0.7;
  PointSet<double> P = PointSet<double>::Zero(3, 2);
  double E = 0.0;

  ComputeP(x, y, P, E, 1.0, 1);

  for (int j = 0; j < 2; ++j) {
    double col_sum = 0.0;
    for (int i = 0; i < 3; ++i) col_sum += P(i, j);
    EXPECT_LT(col_sum, 1.0) << "Column " << j << " should be < 1 with outliers";
  }
}

// ── Identical points ─────────────────────────────────────────────────────────

// Single identical point, no outliers: P must be 1.0.
TEST(ComputeP, SingleIdenticalPoint) {
  PointSet<double> x(1, 2), y(1, 2);
  x(0, 0) = 1.0;
  x(0, 1) = 2.0;
  y = x;
  PointSet<double> P = PointSet<double>::Zero(1, 1);
  double E = 0.0;

  ComputeP(x, y, P, E, 1.0, 0);

  EXPECT_NEAR(P(0, 0), 1.0, 1e-10);
}

// When x == y (same point set) closer matches should dominate each column.
TEST(ComputeP, IdenticalSetsNearDiagonalDominance) {
  PointSet<double> x(2, 2);
  x(0, 0) = 0.0;
  x(0, 1) = 0.0;
  x(1, 0) = 5.0;
  x(1, 1) = 0.0;
  PointSet<double> y = x;
  PointSet<double> P = PointSet<double>::Zero(2, 2);
  double E = 0.0;

  ComputeP(x, y, P, E, 0.5, 0);

  // Each point should predominantly correspond to itself.
  EXPECT_GT(P(0, 0), P(1, 0));  // x[0] closer to y[0] than y[1]
  EXPECT_GT(P(1, 1), P(0, 1));  // x[1] closer to y[1] than y[0]
}

// ── Log-likelihood ───────────────────────────────────────────────────────────

// For a single pair of identical points E should be 0 (log(1) = 0).
TEST(ComputeP, LogLikelihoodIdenticalPoints) {
  PointSet<double> x(1, 2), y(1, 2);
  x(0, 0) = 0.0;
  x(0, 1) = 0.0;
  y = x;
  PointSet<double> P = PointSet<double>::Zero(1, 1);
  double E = 0.0;

  ComputeP(x, y, P, E, 1.0, 0);

  EXPECT_NEAR(E, 0.0, 1e-10);
}

// E should equal -sum_j log(column_sum_j) for a known two-point case.
TEST(ComputeP, LogLikelihoodKnownValue) {
  // x has one point, y has one point at distance sqrt(2); sigma=1
  // P(0,0) = exp(-2 / (2*1)) = exp(-1)
  // column_sum = exp(-1), E = -log(exp(-1)) = 1.0
  PointSet<double> x(1, 2), y(1, 2);
  x(0, 0) = 0.0;
  x(0, 1) = 0.0;
  y(0, 0) = 1.0;
  y(0, 1) = 1.0;
  PointSet<double> P = PointSet<double>::Zero(1, 1);
  double E = 0.0;

  ComputeP(x, y, P, E, 1.0, 0);

  EXPECT_NEAR(E, 1.0, 1e-10);
}

// ── Degenerate sigma (regression test for P.setConstant(0) fix) ────────────────────

// Extremely small sigma with distant points: column_sum falls below 1e-12,
// P must be zeroed out rather than left with unnormalised values.
TEST(ComputeP, DegenerateSigmaZerosP) {
  PointSet<double> x(1, 2), y(1, 2);
  x(0, 0) = 0.0;
  x(0, 1) = 0.0;
  y(0, 0) = 100.0;
  y(0, 1) = 100.0;
  PointSet<double> P = PointSet<double>::Zero(1, 1);
  double E = 0.0;

  ComputeP(x, y, P, E, 1e-10, 0);

  EXPECT_NEAR(P(0, 0), 0.0, 1e-30);
}

// ── Sigma effect ─────────────────────────────────────────────────────────────

// Larger sigma → more uniform correspondence (smaller max column entry).
TEST(ComputeP, LargerSigmaMoreUniform) {
  PointSet<double> x(3, 2), y(3, 2);
  x(0, 0) = 0.0;
  x(0, 1) = 0.0;
  x(1, 0) = 1.0;
  x(1, 1) = 0.0;
  x(2, 0) = 2.0;
  x(2, 1) = 0.0;
  y = x;
  PointSet<double> P_tight = PointSet<double>::Zero(3, 3);
  PointSet<double> P_wide = PointSet<double>::Zero(3, 3);
  double E = 0.0;

  ComputeP(x, y, P_tight, E, 0.1, 0);
  ComputeP(x, y, P_wide, E, 10.0, 0);

  double max_tight = P_tight.maxCoeff();
  double max_wide = P_wide.maxCoeff();
  EXPECT_GT(max_tight, max_wide);
}

// ── ComputePStats ────────────────────────────────────────────────────────────

// The row sums and P * y must match those of ComputeP's full matrix.
TEST(ComputePStats, MatchesFullMatrix) {
  PointSet<double> x(40, 3), y(55, 3);
  for (int i = 0; i < x.rows(); ++i)
    for (int t = 0; t < 3; ++t) x(i, t) = std::sin(1.3 * i + 0.7 * t);
  for (int j = 0; j < y.rows(); ++j)
    for (int t = 0; t < 3; ++t) y(j, t) = std::cos(0.9 * j + 1.1 * t);
  for (int outliers : {0, 1}) {
    PointSet<double> P = PointSet<double>::Zero(40, 55);
    double E_full = 0, E = 0;
    ComputeP(x, y, P, E_full, 0.4, outliers);
    Vector<double> p1;
    PointSet<double> py;
    ASSERT_TRUE(ComputePStats(x, y, 0.4, outliers, &p1, &py, &E));
    EXPECT_NEAR(E, E_full, 1e-10 * std::fabs(E_full));
    const PointSet<double> py_full = P * y;
    for (int i = 0; i < x.rows(); ++i) {
      EXPECT_NEAR(p1[i], P.row(i).sum(), 1e-12) << "row " << i;
      for (int t = 0; t < 3; ++t) EXPECT_NEAR(py(i, t), py_full(i, t), 1e-12);
    }
  }
}

// Where ComputeP zeros P, the statistics are zero and E is left unchanged.
TEST(ComputePStats, DegenerateSigmaGivesZeros) {
  PointSet<double> x = PointSet<double>::Zero(2, 2);
  PointSet<double> y = PointSet<double>::Zero(2, 2);
  x(1, 0) = 1.0;
  y(0, 0) = 5.0;
  y(1, 1) = 5.0;
  Vector<double> p1;
  PointSet<double> py;
  double E = 7.0;
  EXPECT_FALSE(ComputePStats(x, y, 1e-10, 0, &p1, &py, &E));
  EXPECT_EQ(E, 7.0);
  EXPECT_EQ(p1.sum(), 0.0);
  EXPECT_EQ(py.cwiseAbs().sum(), 0.0);
}

}  // namespace
}  // namespace gmmreg
