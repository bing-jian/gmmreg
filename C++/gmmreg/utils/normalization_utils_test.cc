#include "gmmreg/utils/normalization_utils.h"

#include <gtest/gtest.h>

#include <cmath>
#include <cstdlib>

namespace gmmreg {
namespace {

// ── Normalize ────────────────────────────────────────────────────────────────

// Each column of x must have zero mean after normalization
TEST(Normalize, ZeroCentroidAfterNormalization) {
  PointSet<double> x(4, 2);
  x(0, 0) = 1;
  x(0, 1) = 2;
  x(1, 0) = 3;
  x(1, 1) = 4;
  x(2, 0) = 5;
  x(2, 1) = 6;
  x(3, 0) = 7;
  x(3, 1) = 8;
  Vector<double> centroid;
  double scale;
  Normalize(x, centroid, scale);
  for (int d = 0; d < 2; ++d) {
    double mean = 0;
    for (int i = 0; i < 4; ++i) mean += x(i, d);
    mean /= 4;
    EXPECT_NEAR(mean, 0.0, 1e-10) << "column " << d << " not zero-centred";
  }
}

// ||x||_F / sqrt(n) == 1.0 after normalization
TEST(Normalize, FrobeniusNormAfterNormalization) {
  PointSet<double> x(4, 2);
  x(0, 0) = 1;
  x(0, 1) = 2;
  x(1, 0) = 3;
  x(1, 1) = 4;
  x(2, 0) = 5;
  x(2, 1) = 6;
  x(3, 0) = 7;
  x(3, 1) = 8;
  Vector<double> centroid;
  double scale;
  Normalize(x, centroid, scale);
  EXPECT_NEAR(x.norm(), std::sqrt(4.0), 1e-10);
}

// The returned centroid equals the column-wise mean of the original x
TEST(Normalize, ReturnsCorrectCentroid) {
  PointSet<double> x(3, 2);
  x(0, 0) = 2;
  x(0, 1) = 4;
  x(1, 0) = 4;
  x(1, 1) = 6;
  x(2, 0) = 6;
  x(2, 1) = 8;
  Vector<double> centroid;
  double scale;
  Normalize(x, centroid, scale);
  EXPECT_NEAR(centroid[0], 4.0, 1e-10);
  EXPECT_NEAR(centroid[1], 6.0, 1e-10);
}

// The returned scale equals Frobenius-norm of centered x / sqrt(n)
TEST(Normalize, ReturnsCorrectScale) {
  PointSet<double> x(3, 2);
  x(0, 0) = 0;
  x(0, 1) = 0;
  x(1, 0) = 3;
  x(1, 1) = 0;
  x(2, 0) = 0;
  x(2, 1) = 4;
  // centroid = (1, 4/3)
  // centered: (-1,-4/3), (2,-4/3), (-1,8/3)
  // ||centered||_F^2 = 1+16/9 + 4+16/9 + 1+64/9 = 6 + 96/9 = 6 + 32/3
  PointSet<double> x_ref = x;
  Vector<double> centroid_ref(2);
  centroid_ref[0] = 1.0;
  centroid_ref[1] = 4.0 / 3.0;
  x_ref.rowwise() -= centroid_ref.transpose();
  double expected_scale = x_ref.norm() / std::sqrt(3.0);

  Vector<double> centroid;
  double scale;
  Normalize(x, centroid, scale);
  EXPECT_NEAR(scale, expected_scale, 1e-10);
}

// Calling Normalize on an empty matrix must not crash
TEST(Normalize, EmptyMatrixNoOp) {
  PointSet<double> x(0, 2);
  Vector<double> centroid;
  double scale = 0.0;
  EXPECT_NO_THROW(Normalize(x, centroid, scale));
}

// The sums are added in index order, to the last bit: results of the TPS and
// GRBF methods depend on it. `volatile` keeps the compiler, which may rewrite
// arithmetic in this file (-ffast-math), from changing the expected values.
TEST(Normalize, AddsInIndexOrder) {
  std::srand(5);
  for (int n : {2, 7, 98, 1000}) {
    for (int d : {2, 3}) {
      SCOPED_TRACE(::testing::Message() << n << " x " << d);
      PointSet<double> x(n, d);
      for (int i = 0; i < x.size(); ++i) x.data()[i] = 3 + 10.0 * std::rand() / RAND_MAX;
      PointSet<double> expected = x;
      Vector<double> expected_centroid(d);
      for (int k = 0; k < d; ++k) {
        volatile double sum = 0, count = n;
        for (int i = 0; i < n; ++i) sum = sum + x(i, k);
        expected_centroid[k] = sum / count;
      }
      volatile double sum_of_squares = 0;
      for (int i = 0; i < n; ++i) {
        for (int k = 0; k < d; ++k) {
          volatile double centered = x(i, k) - expected_centroid[k];
          volatile double square = centered * centered;
          sum_of_squares = sum_of_squares + square;
          expected(i, k) = centered;
        }
      }
      volatile double norm = std::sqrt(sum_of_squares), root_n = std::sqrt(double(n));
      volatile double expected_scale = norm / root_n;
      volatile double factor = 1 / expected_scale;
      expected *= double(factor);

      Vector<double> centroid;
      double scale;
      Normalize(x, centroid, scale);
      EXPECT_EQ(scale, expected_scale);
      EXPECT_TRUE(centroid == expected_centroid);
      EXPECT_TRUE(x == expected);
    }
  }
}

// ── Denormalize ──────────────────────────────────────────────────────────────

// Denormalize must exactly invert Normalize (round-trip)
TEST(Denormalize, InvertsNormalize) {
  PointSet<double> x_orig(4, 2);
  x_orig(0, 0) = 1;
  x_orig(0, 1) = 2;
  x_orig(1, 0) = 3;
  x_orig(1, 1) = 4;
  x_orig(2, 0) = 5;
  x_orig(2, 1) = 6;
  x_orig(3, 0) = 7;
  x_orig(3, 1) = 8;
  PointSet<double> x = x_orig;
  Vector<double> centroid;
  double scale;
  Normalize(x, centroid, scale);
  Denormalize(x, centroid, scale);
  for (int i = 0; i < 4; ++i)
    for (int d = 0; d < 2; ++d)
      EXPECT_NEAR(x(i, d), x_orig(i, d), 1e-10) << "mismatch at (" << i << ", " << d << ")";
}

// Calling Denormalize on an empty matrix must not crash
TEST(Denormalize, EmptyMatrixNoOp) {
  PointSet<double> x(0, 2);
  Vector<double> centroid = Vector<double>::Zero(2);
  EXPECT_NO_THROW(Denormalize(x, centroid, 1.0));
}

}  // namespace
}  // namespace gmmreg
