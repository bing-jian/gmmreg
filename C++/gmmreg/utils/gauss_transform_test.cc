#include "gmmreg/utils/gauss_transform.h"

#include <gtest/gtest.h>

#include <cstdlib>

namespace gmmreg {
namespace {

// Two identical single points: exp(0) / 1 = 1.0
TEST(GaussTransform, IdenticalSinglePoints) {
  PointSet<double> A(1, 2), B(1, 2);
  A(0, 0) = 1.0;
  A(0, 1) = 2.0;
  B(0, 0) = 1.0;
  B(0, 1) = 2.0;
  EXPECT_DOUBLE_EQ(GaussTransform(A, B, 1.0), 1.0);
}

// Points far apart with small scale: cross-term ≈ 0
TEST(GaussTransform, DistantPointsSmallScale) {
  PointSet<double> A(1, 2), B(1, 2);
  A(0, 0) = 0.0;
  A(0, 1) = 0.0;
  B(0, 0) = 100.0;
  B(0, 1) = 100.0;
  EXPECT_NEAR(GaussTransform(A, B, 0.01), 0.0, 1e-10);
}

// GaussTransform(A, B, s) == GaussTransform(B, A, s)
TEST(GaussTransform, Symmetry) {
  PointSet<double> A(3, 2), B(4, 2);
  A(0, 0) = 0.0;
  A(0, 1) = 0.0;
  A(1, 0) = 1.0;
  A(1, 1) = 0.0;
  A(2, 0) = 0.0;
  A(2, 1) = 1.0;
  B(0, 0) = 0.5;
  B(0, 1) = 0.5;
  B(1, 0) = 1.5;
  B(1, 1) = 0.5;
  B(2, 0) = 0.5;
  B(2, 1) = 1.5;
  B(3, 0) = 1.5;
  B(3, 1) = 1.5;
  double scale = 0.5;
  EXPECT_NEAR(GaussTransform(A, B, scale), GaussTransform(B, A, scale), 1e-10);
}

// Larger scale → higher cross-term for the same point pair
TEST(GaussTransform, ScaleSensitivity) {
  PointSet<double> A(1, 2), B(1, 2);
  A(0, 0) = 0.0;
  A(0, 1) = 0.0;
  B(0, 0) = 1.0;
  B(0, 1) = 0.0;
  EXPECT_LT(GaussTransform(A, B, 0.1), GaussTransform(A, B, 10.0));
}

// Result is always in (0, 1]
TEST(GaussTransform, ResultInRange) {
  PointSet<double> A(3, 2), B(3, 2);
  A.setZero();
  B.setZero();
  A(0, 0) = 0.1;
  A(1, 0) = 0.5;
  A(2, 0) = 0.9;
  B(0, 1) = 0.2;
  B(1, 1) = 0.6;
  B(2, 1) = 0.8;
  double result = GaussTransform(A, B, 0.3);
  EXPECT_GT(result, 0.0);
  EXPECT_LE(result, 1.0);
}

// Verify gradient against finite differences
TEST(GaussTransform, GradientNumericalCheck) {
  PointSet<double> A(3, 2), B(4, 2);
  A(0, 0) = 0.1;
  A(0, 1) = 0.2;
  A(1, 0) = 0.5;
  A(1, 1) = 0.3;
  A(2, 0) = 0.8;
  A(2, 1) = 0.7;
  B(0, 0) = 0.2;
  B(0, 1) = 0.4;
  B(1, 0) = 0.6;
  B(1, 1) = 0.1;
  B(2, 0) = 0.3;
  B(2, 1) = 0.9;
  B(3, 0) = 0.7;
  B(3, 1) = 0.5;
  double scale = 0.5;

  PointSet<double> gradient = PointSet<double>::Zero(3, 2);
  GaussTransform(A, B, scale, gradient);

  const double eps = 1e-5;
  for (int i = 0; i < 3; ++i) {
    for (int d = 0; d < 2; ++d) {
      PointSet<double> A_plus = A, A_minus = A;
      A_plus(i, d) += eps;
      A_minus(i, d) -= eps;
      double fd =
          (GaussTransform(A_plus, B, scale) - GaussTransform(A_minus, B, scale)) / (2.0 * eps);
      EXPECT_NEAR(gradient(i, d), fd, 1e-5) << "Gradient mismatch at (" << i << ", " << d << ")";
    }
  }
}

// ── Storage ──────────────────────────────────────────────────────────────────

PointSet<double> RandomPointSet(int rows, int cols, unsigned seed) {
  std::srand(seed);
  PointSet<double> m(rows, cols);
  for (int i = 0; i < rows; ++i)
    for (int j = 0; j < cols; ++j) m(i, j) = std::rand() / double(RAND_MAX) * 2.0 - 1.0;
  return m;
}

// Any storage gives the same bits: a point set (viewed), and a column-major
// matrix and a non-contiguous block (both copied).
TEST(GaussTransform, SameResultForAnyStorage) {
  const PointSet<double> A = RandomPointSet(50, 3, 11), B = RandomPointSet(40, 3, 12);
  PointSet<double> expected(50, 3);
  const double f = GaussTransform(A.data(), B.data(), 50, 40, 3, 0.4, expected.data());

  PointSet<double> g;
  EXPECT_EQ(GaussTransform(A, B, 0.4, g), f);
  EXPECT_TRUE(g == expected);

  const DenseMatrix<double> A_colmajor = A;
  EXPECT_EQ(GaussTransform(A_colmajor, B, 0.4, g), f);
  EXPECT_TRUE(g == expected);

  PointSet<double> wide = PointSet<double>::Zero(50, 5);
  wide.leftCols(3) = A;
  EXPECT_EQ(GaussTransform(wide.leftCols(3), B, 0.4, g), f);
  EXPECT_TRUE(g == expected);
  EXPECT_EQ(g.rows(), 50);
  EXPECT_EQ(g.cols(), 3);
}

}  // namespace
}  // namespace gmmreg
