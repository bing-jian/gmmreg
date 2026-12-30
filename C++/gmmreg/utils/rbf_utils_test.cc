#include "gmmreg/utils/rbf_utils.h"

#include <gtest/gtest.h>
#include <vnl/algo/vnl_qr.h>
#include <vnl/vnl_matrix.h>

#include <cmath>
#include <cstdlib>

#include "gmmreg/utils/vnl_eigen.h"

namespace gmmreg {
namespace {

// ── GaussianAffinityMatrix ───────────────────────────────────────────────────

// Identical points → affinity = 1.0
TEST(GaussianAffinityMatrix, IdenticalPoints) {
  double A[] = {1.0, 2.0};
  double B[] = {1.0, 2.0};
  double dist[1];
  GaussianAffinityMatrix(A, B, 1, 1, 2, 1.0, dist);
  EXPECT_NEAR(dist[0], 1.0, 1e-10);
}

// Very distant points with small scale → affinity ≈ 0
TEST(GaussianAffinityMatrix, DistantPointsSmallScale) {
  double A[] = {0.0, 0.0};
  double B[] = {1000.0, 1000.0};
  double dist[1];
  GaussianAffinityMatrix(A, B, 1, 1, 2, 0.01, dist);
  EXPECT_NEAR(dist[0], 0.0, 1e-10);
}

// Larger scale → larger affinity for the same pair of points
TEST(GaussianAffinityMatrix, LargerScaleHigherAffinity) {
  double A[] = {0.0, 0.0};
  double B[] = {1.0, 0.0};
  double d_tight[1], d_wide[1];
  GaussianAffinityMatrix(A, B, 1, 1, 2, 0.1, d_tight);
  GaussianAffinityMatrix(A, B, 1, 1, 2, 10.0, d_wide);
  EXPECT_LT(d_tight[0], d_wide[0]);
}

// Swapping A and B transposes the output matrix
TEST(GaussianAffinityMatrix, SwapTransposesResult) {
  double A[] = {0.0, 0.0, 1.0, 0.0};
  double B[] = {0.5, 0.5, 1.5, 0.5};
  double dAB[4], dBA[4];
  GaussianAffinityMatrix(A, B, 2, 2, 2, 1.0, dAB);
  GaussianAffinityMatrix(B, A, 2, 2, 2, 1.0, dBA);
  // dAB[i*2+j] == dBA[j*2+i]
  EXPECT_NEAR(dAB[0], dBA[0], 1e-10);
  EXPECT_NEAR(dAB[1], dBA[2], 1e-10);
  EXPECT_NEAR(dAB[2], dBA[1], 1e-10);
  EXPECT_NEAR(dAB[3], dBA[3], 1e-10);
}

// ── ComputeTPSKernel ─────────────────────────────────────────────────────────

// U is m×n and K is n×n
TEST(ComputeTPSKernel, OutputSizes) {
  PointSet<double> model(4, 2), ctrl(3, 2);
  model.setZero();
  ctrl.setZero();
  // Scatter points so they are distinct and r > eps
  for (int i = 0; i < 4; ++i) {
    model(i, 0) = i * 1.0;
    model(i, 1) = 0.0;
  }
  for (int i = 0; i < 3; ++i) {
    ctrl(i, 0) = i * 1.5;
    ctrl(i, 1) = 1.0;
  }
  DenseMatrix<double> U, K;
  ComputeTPSKernel(model, ctrl, U, K);
  EXPECT_EQ(U.rows(), 4);
  EXPECT_EQ(U.cols(), 3);
  EXPECT_EQ(K.rows(), 3);
  EXPECT_EQ(K.cols(), 3);
}

// Diagonal of K is 0 (same point: r = 0, skipped by eps guard)
TEST(ComputeTPSKernel, KDiagonalZero2D) {
  PointSet<double> pts(3, 2);
  pts(0, 0) = 0.0;
  pts(0, 1) = 0.0;
  pts(1, 0) = 1.0;
  pts(1, 1) = 0.0;
  pts(2, 0) = 0.0;
  pts(2, 1) = 1.0;
  DenseMatrix<double> U, K;
  ComputeTPSKernel(pts, pts, U, K);
  for (int i = 0; i < 3; ++i) EXPECT_NEAR(K(i, i), 0.0, 1e-10) << "K(" << i << "," << i << ") != 0";
}

// K must be symmetric
TEST(ComputeTPSKernel, KSymmetric2D) {
  PointSet<double> pts(3, 2);
  pts(0, 0) = 0.0;
  pts(0, 1) = 0.0;
  pts(1, 0) = 1.0;
  pts(1, 1) = 0.0;
  pts(2, 0) = 0.0;
  pts(2, 1) = 1.0;
  DenseMatrix<double> U, K;
  ComputeTPSKernel(pts, pts, U, K);
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) EXPECT_NEAR(K(i, j), K(j, i), 1e-10);
}

// ── ComputeGaussianKernel ────────────────────────────────────────────────────

// When model == ctrl_pts the function sets K = G
TEST(ComputeGaussianKernel, GEqualsKWhenModelIsCtrlPts) {
  PointSet<double> pts(3, 2);
  pts(0, 0) = 0.0;
  pts(0, 1) = 0.0;
  pts(1, 0) = 1.0;
  pts(1, 1) = 0.0;
  pts(2, 0) = 0.5;
  pts(2, 1) = 0.5;
  DenseMatrix<double> G, K;
  ComputeGaussianKernel(pts, pts, G, K, 1.0);
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) EXPECT_NEAR(G(i, j), K(i, j), 1e-10);
}

// Diagonal of G is 1.0 when model == ctrl_pts (distance 0 → exp(0) = 1)
TEST(ComputeGaussianKernel, DiagonalIsOneWhenModelIsCtrlPts) {
  PointSet<double> pts(3, 2);
  pts(0, 0) = 0.0;
  pts(0, 1) = 0.0;
  pts(1, 0) = 1.0;
  pts(1, 1) = 0.0;
  pts(2, 0) = 0.5;
  pts(2, 1) = 0.5;
  DenseMatrix<double> G, K;
  ComputeGaussianKernel(pts, pts, G, K, 1.0);
  for (int i = 0; i < 3; ++i) EXPECT_NEAR(G(i, i), 1.0, 1e-10) << "G(" << i << "," << i << ") != 1";
}

// K is symmetric (ctrl_pts self-affinity)
TEST(ComputeGaussianKernel, KSymmetric) {
  PointSet<double> model(4, 2), ctrl(3, 2);
  model(0, 0) = 0.1;
  model(0, 1) = 0.2;
  model(1, 0) = 0.5;
  model(1, 1) = 0.3;
  model(2, 0) = 0.8;
  model(2, 1) = 0.7;
  model(3, 0) = 0.3;
  model(3, 1) = 0.9;
  ctrl(0, 0) = 0.2;
  ctrl(0, 1) = 0.4;
  ctrl(1, 0) = 0.6;
  ctrl(1, 1) = 0.1;
  ctrl(2, 0) = 0.3;
  ctrl(2, 1) = 0.8;
  DenseMatrix<double> G, K;
  ComputeGaussianKernel(model, ctrl, G, K, 1.0);
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) EXPECT_NEAR(K(i, j), K(j, i), 1e-10);
}

// ── ComputeTPSKernel matches its definition ──────────────────────────────────

namespace {

PointSet<double> RandomPoints(int rows, int cols, unsigned seed) {
  std::srand(seed);
  PointSet<double> m(rows, cols);
  for (int i = 0; i < rows; ++i)
    for (int j = 0; j < cols; ++j) m(i, j) = std::rand() / double(RAND_MAX) * 2.0 - 1.0;
  return m;
}

// The definition, pair by pair.
void ReferenceTPSKernel(const PointSet<double>& model, const PointSet<double>& ctrl_pts,
                        DenseMatrix<double>& U, DenseMatrix<double>& K) {
  const int m = model.rows(), n = ctrl_pts.rows(), d = ctrl_pts.cols();
  const auto basis = [d](double r2) {
    if (d == 3) return -std::sqrt(r2);
    return r2 > 1e-6 ? r2 * std::log(r2) / 2 : 0.0;
  };
  U.resize(m, n);
  K.resize(n, n);
  for (int j = 0; j < n; ++j) {
    for (int i = 0; i < m; ++i) U(i, j) = basis((model.row(i) - ctrl_pts.row(j)).squaredNorm());
    for (int i = 0; i < n; ++i) K(i, j) = basis((ctrl_pts.row(i) - ctrl_pts.row(j)).squaredNorm());
  }
}

}  // namespace

TEST(ComputeTPSKernel, MatchesReference) {
  for (int d : {2, 3}) {
    PointSet<double> model = RandomPoints(40, d, 1), ctrl = RandomPoints(12, d, 2);
    DenseMatrix<double> U, K, U_ref, K_ref;
    ComputeTPSKernel(model, ctrl, U, K);
    ReferenceTPSKernel(model, ctrl, U_ref, K_ref);
    EXPECT_LT((U - U_ref).cwiseAbs().maxCoeff(), 1e-14) << "d=" << d;
    EXPECT_LT((K - K_ref).cwiseAbs().maxCoeff(), 1e-14) << "d=" << d;
    // Model points equal to the control points (r = 0 on the diagonal).
    ComputeTPSKernel(ctrl, ctrl, U, K);
    ReferenceTPSKernel(ctrl, ctrl, U_ref, K_ref);
    EXPECT_LT((U - U_ref).cwiseAbs().maxCoeff(), 1e-14) << "d=" << d << ", model = ctrl";
    EXPECT_LT((K - K_ref).cwiseAbs().maxCoeff(), 1e-14) << "d=" << d << ", model = ctrl";
  }
}

// Points closer than the 2D cutoff (r^2 <= 1e-6) get a zero kernel value.
TEST(ComputeTPSKernel, NearbyPointsBelowCutoffAreZero2D) {
  PointSet<double> model(1, 2), ctrl(2, 2);
  model(0, 0) = 0.0;
  model(0, 1) = 0.0;
  ctrl(0, 0) = 5e-4;
  ctrl(0, 1) = 0.0;  // r^2 = 2.5e-7
  ctrl(1, 0) = 1.0;
  ctrl(1, 1) = 0.0;  // r^2 = 1
  DenseMatrix<double> U, K;
  ComputeTPSKernel(model, ctrl, U, K);
  EXPECT_EQ(U(0, 0), 0.0);
  EXPECT_EQ(U(0, 1), 0.0);  // r^2 log r^2 / 2 = 0 at r^2 = 1
  EXPECT_NEAR(K(0, 1), (1 - 5e-4) * (1 - 5e-4) * std::log((1 - 5e-4) * (1 - 5e-4)) / 2, 1e-15);
}

// ── Storage and shape ────────────────────────────────────────────────────────

TEST(ComputeTPSKernel, SameResultForAnyStorage) {
  const PointSet<double> model = RandomPoints(30, 3, 3), ctrl = RandomPoints(10, 3, 4);
  const DenseMatrix<double> ctrl_colmajor = ctrl;
  DenseMatrix<double> U, K, U2, K2;
  ComputeTPSKernel(model, ctrl, U, K);
  ComputeTPSKernel(model, ctrl_colmajor, U2, K2);
  EXPECT_TRUE(U == U2);
  EXPECT_TRUE(K == K2);
}

// The files written by versions that used vnl_qr hold coordinates in its
// basis. Eigen's is the same, signs included, so they can still be read.
TEST(TpsNullSpace, MatchesVnlQr) {
  for (int d : {2, 3}) {
    const int n = 40;
    const PointSet<double> ctrl = RandomPoints(n, d, 8);
    const DenseMatrix<double> basis = TpsNullSpace(ctrl);
    ASSERT_EQ(basis.rows(), n);
    ASSERT_EQ(basis.cols(), n - d - 1);

    vnl_matrix<double> Pn(n, d + 1, 1.0);
    AsEigen(Pn).rightCols(d) = ctrl;
    const vnl_matrix<double> expected = vnl_qr<double>(Pn).Q().extract(n, n - d - 1, 0, d + 1);
    EXPECT_LT((basis - AsEigen(expected)).cwiseAbs().maxCoeff(), 1e-13) << "d=" << d;
    EXPECT_LT((AsEigen(Pn).transpose() * basis).cwiseAbs().maxCoeff(), 1e-13) << "d=" << d;
  }
}

TEST(ComputeGaussianKernel, MatchesFormulaForAnyStorage) {
  const PointSet<double> model = RandomPoints(30, 2, 5), ctrl = RandomPoints(10, 2, 6);
  const DenseMatrix<double> model_colmajor = model;
  DenseMatrix<double> G, K, G2, K2;
  ComputeGaussianKernel(model, ctrl, G, K, 0.7);
  ComputeGaussianKernel(model_colmajor, ctrl, G2, K2, 0.7);
  EXPECT_TRUE(G == G2);
  EXPECT_TRUE(K == K2);
  for (int i = 0; i < 30; ++i)
    for (int j = 0; j < 10; ++j)
      EXPECT_NEAR(G(i, j), std::exp(-(model.row(i) - ctrl.row(j)).squaredNorm() / (2 * 0.7 * 0.7)),
                  1e-15);
}

TEST(ComputeGaussianKernel, KEqualsGWhenModelIsCtrlPts) {
  const PointSet<double> pts = RandomPoints(8, 3, 7);
  DenseMatrix<double> G, K;
  ComputeGaussianKernel(pts, pts, G, K, 1.0);
  EXPECT_TRUE(G == K);
  EXPECT_EQ(G.rows(), 8);
}

}  // namespace
}  // namespace gmmreg
