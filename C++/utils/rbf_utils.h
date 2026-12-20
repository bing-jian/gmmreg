#ifndef GMMREG_UTILS_RBF_UTILS_H_
#define GMMREG_UTILS_RBF_UTILS_H_

#include <vnl/vnl_matrix.h>
#include <vnl/vnl_vector.h>

#include "eigen_types.h"

namespace gmmreg {

// dist[i * n + j] = exp(-|A_i - B_j|^2 / (2 scale^2)), with A (m x dim) and
// B (n x dim) stored row by row.
template <typename T>
void GaussianAffinityMatrix(const T* A, const T* B, int m, int n, int dim,
                            T scale, T* dist);

// Thin-plate spline kernels: U (m x n) between the model and the control
// points, K (n x n) among the control points. The kernel is r^2 log(r^2) / 2
// in 2D (0 for r^2 <= 1e-6) and -r in 3D.
template <typename DerivedM, typename DerivedC>
void ComputeTPSKernel(const Eigen::MatrixBase<DerivedM>& model,
                      const Eigen::MatrixBase<DerivedC>& ctrl_pts,
                      DenseMatrix<typename DerivedM::Scalar>& U,
                      DenseMatrix<typename DerivedM::Scalar>& K);

template <typename T>
void ComputeTPSKernel(const vnl_matrix<T>& model, const vnl_matrix<T>& ctrl_pts,
                      vnl_matrix<T>& U, vnl_matrix<T>& K);

// Gaussian kernels with width `beta`: G (m x n) between the model and the
// control points, K (n x n) among the control points.
template <typename DerivedM, typename DerivedC>
void ComputeGaussianKernel(const Eigen::MatrixBase<DerivedM>& model,
                           const Eigen::MatrixBase<DerivedC>& ctrl_pts,
                           DenseMatrix<typename DerivedM::Scalar>& G,
                           DenseMatrix<typename DerivedM::Scalar>& K,
                           typename DerivedM::Scalar beta);

template <typename T>
void ComputeGaussianKernel(const vnl_matrix<T>& model,
                           const vnl_matrix<T>& ctrl_pts, vnl_matrix<T>& G,
                           vnl_matrix<T>& K, T beta);

}  // namespace gmmreg

#include "rbf_utils.cc"

#endif // GMMREG_UTILS_RBF_UTILS_H_
