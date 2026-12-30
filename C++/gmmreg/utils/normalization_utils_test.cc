#include "gmmreg/utils/normalization_utils.h"

#include <gtest/gtest.h>
#include <vnl/vnl_matrix.h>
#include <vnl/vnl_vector.h>

#include <cmath>
#include <cstdlib>

#include "gmmreg/utils/vnl_eigen.h"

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

// The same bits as vnl, as in the earlier version: results of the non-rigid
// methods depend on them.
TEST(Normalize, MatchesVnlBitForBit) {
  std::srand(5);
  for (int n : {2, 7, 98, 1000}) {
    for (int d : {2, 3}) {
      PointSet<double> x(n, d);
      for (int i = 0; i < x.size(); ++i) x.data()[i] = 3 + 10.0 * std::rand() / RAND_MAX;
      vnl_matrix<double> v;
      CopyToVnl(x, v);
      vnl_vector<double> c(d);
      for (int k = 0; k < d; ++k) c[k] = v.get_column(k).mean();
      for (unsigned i = 0; i < v.rows(); ++i) v.set_row(i, v.get_row(i) - c);
      const double s = v.frobenius_norm() / std::sqrt(double(n));
      v *= 1 / s;

      Vector<double> centroid;
      double scale;
      Normalize(x, centroid, scale);
      EXPECT_EQ(scale, s) << n << " x " << d;
      for (int k = 0; k < d; ++k) EXPECT_EQ(centroid[k], c[k]) << n << " x " << d;
      EXPECT_TRUE(x == AsEigen(v)) << n << " x " << d;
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
