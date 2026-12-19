#include "rbf_utils.h"

#include <cmath>
#include <type_traits>

#include "macros.h"
#include "vnl_eigen.h"

namespace gmmreg {

template <typename T>
void GaussianAffinityMatrix(const T* A, const T* B, int m, int n, int dim,
                            T scale, T* dist) {
  scale = -2.0 * SQR(scale);
  int k = 0;
  for (int i = 0; i < m; ++i) {
    for (int j = 0; j < n; ++j) {
      T dist_ij = 0;
      for (int d = 0; d < dim; ++d) {
        dist_ij += SQR(A[i * dim + d] - B[j * dim + d]);
      }
      dist[k] = exp(dist_ij / scale);
      ++k;
    }
  }
}

namespace internal {

// Squared distance between row i of A and row j of B, summed in coordinate
// order.
template <typename DerivedA, typename DerivedB>
typename DerivedA::Scalar SquaredDistance(const Eigen::MatrixBase<DerivedA>& A,
                                          int i,
                                          const Eigen::MatrixBase<DerivedB>& B,
                                          int j) {
  typename DerivedA::Scalar r = 0;
  for (int k = 0; k < A.cols(); ++k) {
    r += SQR(A(i, k) - B(j, k));
  }
  return r;
}

// The TPS radial basis function of the squared distance r2 in dimension d.
template <typename T>
T TpsBasis(T r2, int d) {
  if (d == 2) {
    return r2 > T(1e-6) ? r2 * std::log(r2) / 2 : T(0);
  }
  if (d == 3) {
    return -std::sqrt(r2);
  }
  return T(0);
}

}  // namespace internal

// reference:  Landmark-based Image Analysis, Karl Rohr, p195
template <typename DerivedM, typename DerivedC>
void ComputeTPSKernel(const Eigen::MatrixBase<DerivedM>& model,
                      const Eigen::MatrixBase<DerivedC>& ctrl_pts,
                      DenseMatrix<typename DerivedM::Scalar>& U,
                      DenseMatrix<typename DerivedM::Scalar>& K) {
  static_assert(std::is_same<typename DerivedM::Scalar,
                             typename DerivedC::Scalar>::value,
                "model and ctrl_pts must have the same scalar type");
  const int m = model.rows();
  const int n = ctrl_pts.rows();
  const int d = ctrl_pts.cols();
  U.setZero(m, n);
  K.setZero(n, n);
  for (int j = 0; j < n; ++j) {
    for (int i = 0; i < m; ++i) {
      U(i, j) = internal::TpsBasis(internal::SquaredDistance(model, i, ctrl_pts, j), d);
    }
  }
  for (int j = 0; j < n; ++j) {
    for (int i = 0; i < j; ++i) {
      K(i, j) = K(j, i) =
          internal::TpsBasis(internal::SquaredDistance(ctrl_pts, i, ctrl_pts, j), d);
    }
  }
}

template <typename T>
void ComputeTPSKernel(const vnl_matrix<T>& model, const vnl_matrix<T>& ctrl_pts,
                      vnl_matrix<T>& U, vnl_matrix<T>& K) {
  DenseMatrix<T> u, k;
  ComputeTPSKernel(AsEigen(model), AsEigen(ctrl_pts), u, k);
  CopyToVnl(u, U);
  CopyToVnl(k, K);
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
template <typename DerivedM, typename DerivedC>
void ComputeGaussianKernel(const Eigen::MatrixBase<DerivedM>& model,
                           const Eigen::MatrixBase<DerivedC>& ctrl_pts,
                           DenseMatrix<typename DerivedM::Scalar>& G,
                           DenseMatrix<typename DerivedM::Scalar>& K,
                           typename DerivedM::Scalar beta) {
  using T = typename DerivedM::Scalar;
  static_assert(std::is_same<T, typename DerivedC::Scalar>::value,
                "model and ctrl_pts must have the same scalar type");
  const ContiguousRows<DerivedM> x(model);
  const ContiguousRows<DerivedC> y(ctrl_pts);
  const int m = x.rows(), n = y.rows(), d = y.cols();

  PointSet<T> rows(m, n);  // GaussianAffinityMatrix writes row by row
  GaussianAffinityMatrix(x.data(), y.data(), m, n, d, beta, rows.data());
  G = rows;

  if (m == n && model.cols() == ctrl_pts.cols() && model == ctrl_pts) {
    K = G;
  } else {
    rows.resize(n, n);
    GaussianAffinityMatrix(y.data(), y.data(), n, n, d, beta, rows.data());
    K = rows;
  }
}

template <typename T>
void ComputeGaussianKernel(const vnl_matrix<T>& model,
                           const vnl_matrix<T>& ctrl_pts, vnl_matrix<T>& G,
                           vnl_matrix<T>& K, T beta) {
  DenseMatrix<T> g, k;
  ComputeGaussianKernel(AsEigen(model), AsEigen(ctrl_pts), g, k, beta);
  CopyToVnl(g, G);
  CopyToVnl(k, K);
}

}  // namespace gmmreg
