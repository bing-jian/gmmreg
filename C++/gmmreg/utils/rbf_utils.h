#ifndef GMMREG_UTILS_RBF_UTILS_H_
#define GMMREG_UTILS_RBF_UTILS_H_

#include <vnl/vnl_matrix.h>
#include <vnl/vnl_vector.h>

#include <Eigen/QR>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <type_traits>

#include "gmmreg/utils/eigen_types.h"
#include "gmmreg/utils/math_utils.h"

namespace gmmreg {

template <typename T>
void GaussianAffinityMatrix(const T* A, const T* B, int m, int n, int dim, T scale, T* dist);

template <typename T>
void ComputeTPSKernel(const vnl_matrix<T>& model, const vnl_matrix<T>& ctrl_pts, vnl_matrix<T>& U,
                      vnl_matrix<T>& K);

template <typename T>
void ComputeGaussianKernel(const vnl_matrix<T>& model, const vnl_matrix<T>& ctrl_pts,
                           vnl_matrix<T>& G, vnl_matrix<T>& K, T beta);

// The same kernels for Eigen point sets (one point per row, any storage
// order).
template <typename DerivedM, typename DerivedC>
void ComputeTPSKernel(const Eigen::MatrixBase<DerivedM>& model,
                      const Eigen::MatrixBase<DerivedC>& ctrl_pts,
                      DenseMatrix<typename DerivedM::Scalar>& U,
                      DenseMatrix<typename DerivedM::Scalar>& K);

// An orthonormal basis, n x (n - d - 1), of the TPS coefficients that carry
// no affine part: those orthogonal to the columns of [1 ctrl_pts]. The
// final_tps parameters are coordinates in this basis, so it must stay the one
// gmmreg_transform uses (the trailing columns of a Householder QR's Q).
template <typename Derived>
DenseMatrix<typename Derived::Scalar> TpsNullSpace(const Eigen::MatrixBase<Derived>& ctrl_pts);

template <typename DerivedM, typename DerivedC>
void ComputeGaussianKernel(const Eigen::MatrixBase<DerivedM>& model,
                           const Eigen::MatrixBase<DerivedC>& ctrl_pts,
                           DenseMatrix<typename DerivedM::Scalar>& G,
                           DenseMatrix<typename DerivedM::Scalar>& K,
                           typename DerivedM::Scalar beta);

template <typename T>
void GaussianAffinityMatrix(const T* A, const T* B, int m, int n, int dim, T scale, T* dist) {
  scale = -2.0 * Square(scale);
  int k = 0;
#pragma omp for
  for (int i = 0; i < m; ++i) {
    for (int j = 0; j < n; ++j) {
      T dist_ij = 0;
      for (int d = 0; d < dim; ++d) {
        dist_ij += Square(A[i * dim + d] - B[j * dim + d]);
      }
      dist[k] = exp(dist_ij / scale);
      ++k;
    }
  }
}

namespace internal {

// The TPS radial basis function of the squared distance r2 between two points
// of dimension d: r^2 log(r^2) / 2 in 2D (0 for r^2 <= 1e-6), -r in 3D, and 0
// for any other dimension.
template <typename T>
inline T TpsBasis(T r2, int d) {
  if (d == 2) {
    return r2 > T(1e-6) ? r2 * std::log(r2) / 2 : T(0);
  }
  if (d == 3) {
    return -std::sqrt(r2);
  }
  return T(0);
}

// Squared distance between two points of dimension d, summed in coordinate
// order.
template <typename T>
inline T SquaredDistance(const T* a, const T* b, int d) {
  T r2 = 0;
  for (int k = 0; k < d; ++k) {
    r2 += Square(a[k] - b[k]);
  }
  return r2;
}

// out[i * nb + j] = TpsBasis(|a_i - b_j|^2), for na points a and nb points b
// stored row by row.
template <typename T>
void FillTpsKernel(const T* a, int na, const T* b, int nb, int d, T* out) {
  for (int i = 0; i < na; ++i) {
    for (int j = 0; j < nb; ++j) {
      out[i * static_cast<size_t>(nb) + j] = TpsBasis(SquaredDistance(a + i * d, b + j * d, d), d);
    }
  }
}

// The same among the n points c. The result is symmetric, so it suits
// row-major and column-major matrices alike.
template <typename T>
void FillSymmetricTpsKernel(const T* c, int n, int d, T* out) {
  const size_t stride = n;
  for (int i = 0; i < n; ++i) {
    out[i * stride + i] = T(0);
    for (int j = i + 1; j < n; ++j) {
      out[i * stride + j] = out[j * stride + i] =
          TpsBasis(SquaredDistance(c + i * d, c + j * d, d), d);
    }
  }
}

}  // namespace internal

// TODO: add one more version when the model is same as ctrl_pts
// reference:  Landmark-based Image Analysis, Karl Rohr, p195
//
// Reads the rows of model and ctrl_pts in place (vnl_matrix stores each row
// contiguously) rather than copying two vnl_vectors per pair, which made this
// 4-6 times slower with the same results.
template <typename T>
void ComputeTPSKernel(const vnl_matrix<T>& model, const vnl_matrix<T>& ctrl_pts, vnl_matrix<T>& U,
                      vnl_matrix<T>& K) {
  const int m = model.rows();
  const int n = ctrl_pts.rows();
  const int d = ctrl_pts.cols();
  // asssert(model.cols()==d==(2|3));
  K.set_size(n, n);
  U.set_size(m, n);
  internal::FillTpsKernel(model.data_block(), m, ctrl_pts.data_block(), n, d, U.data_block());
  internal::FillSymmetricTpsKernel(ctrl_pts.data_block(), n, d, K.data_block());
}

template <typename DerivedM, typename DerivedC>
void ComputeTPSKernel(const Eigen::MatrixBase<DerivedM>& model,
                      const Eigen::MatrixBase<DerivedC>& ctrl_pts,
                      DenseMatrix<typename DerivedM::Scalar>& U,
                      DenseMatrix<typename DerivedM::Scalar>& K) {
  static_assert(std::is_same_v<typename DerivedM::Scalar, typename DerivedC::Scalar>,
                "model and ctrl_pts must have the same scalar type");
  const ContiguousRows<DerivedM> x(model);
  const ContiguousRows<DerivedC> c(ctrl_pts);
  U.resize(x.rows(), c.rows());
  K.resize(c.rows(), c.rows());
  // U is column-major: its transpose, row by row.
  internal::FillTpsKernel(c.data(), c.rows(), x.data(), x.rows(), c.cols(), U.data());
  internal::FillSymmetricTpsKernel(c.data(), c.rows(), c.cols(), K.data());
}

template <typename Derived>
DenseMatrix<typename Derived::Scalar> TpsNullSpace(const Eigen::MatrixBase<Derived>& ctrl_pts) {
  using Matrix = DenseMatrix<typename Derived::Scalar>;
  const Eigen::Index n = ctrl_pts.rows(), d = ctrl_pts.cols();
  assert(n > d + 1);
  Matrix Pn(n, d + 1);
  Pn.col(0).setOnes();
  Pn.rightCols(d) = ctrl_pts;
  const Eigen::HouseholderQR<Matrix> qr(Pn);
  // The last n - d - 1 columns of the full n x n Q.
  Matrix null_space = Matrix::Zero(n, n - d - 1);
  null_space.bottomRows(n - d - 1).setIdentity();
  null_space.applyOnTheLeft(qr.householderQ());
  return null_space;
}

/*
   Matlab code in cpd_G.m:
   k=-2*beta^2;
   [n, d]=size(x);  [m, d]=size(y);

   G=repmat(x,[1 1 m])-permute(repmat(y,[1 1 n]),[3 2 1]);
   G=squeeze(sum(G.^2,2));
   G=G/k;
   G=exp(G);
   */
template <typename T>
void ComputeGaussianKernel(const vnl_matrix<T>& model, const vnl_matrix<T>& ctrl_pts,
                           vnl_matrix<T>& G, vnl_matrix<T>& K, T lambda) {
  int m, n, d;
  m = model.rows();
  n = ctrl_pts.rows();
  d = ctrl_pts.cols();
  // asssert(model.cols()==d);
  // assert(lambda>0);

  G.set_size(m, n);
  GaussianAffinityMatrix(model.data_block(), ctrl_pts.data_block(), m, n, d, lambda,
                         G.data_block());

  if (model == ctrl_pts) {
    K = G;
  } else {
    K.set_size(n, n);
    GaussianAffinityMatrix(ctrl_pts.data_block(), ctrl_pts.data_block(), n, n, d, lambda,
                           K.data_block());
  }
}

template <typename DerivedM, typename DerivedC>
void ComputeGaussianKernel(const Eigen::MatrixBase<DerivedM>& model,
                           const Eigen::MatrixBase<DerivedC>& ctrl_pts,
                           DenseMatrix<typename DerivedM::Scalar>& G,
                           DenseMatrix<typename DerivedM::Scalar>& K,
                           typename DerivedM::Scalar beta) {
  using T = typename DerivedM::Scalar;
  static_assert(std::is_same_v<T, typename DerivedC::Scalar>,
                "model and ctrl_pts must have the same scalar type");
  const ContiguousRows<DerivedM> x(model);
  const ContiguousRows<DerivedC> y(ctrl_pts);
  const int m = x.rows(), n = y.rows(), d = y.cols();

  PointSet<T> rows(m, n);  // GaussianAffinityMatrix writes row by row
  GaussianAffinityMatrix(x.data(), y.data(), m, n, d, beta, rows.data());
  G = rows;

  if (m == n && x.cols() == d && model == ctrl_pts) {
    K = G;
  } else {
    rows.resize(n, n);
    GaussianAffinityMatrix(y.data(), y.data(), n, n, d, beta, rows.data());
    K = rows;
  }
}

}  // namespace gmmreg

#endif  // GMMREG_UTILS_RBF_UTILS_H_
