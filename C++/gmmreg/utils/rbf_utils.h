#ifndef GMMREG_UTILS_RBF_UTILS_H_
#define GMMREG_UTILS_RBF_UTILS_H_

#include <vnl/vnl_matrix.h>
#include <vnl/vnl_vector.h>
#include <cmath>
#include "gmmreg/utils/math_utils.h"

namespace gmmreg {

template <typename T>
void GaussianAffinityMatrix(const T* A, const T* B, int m, int n, int dim,
                            T scale, T* dist);

template <typename T>
void ComputeTPSKernel(const vnl_matrix<T>& model, const vnl_matrix<T>& ctrl_pts,
                      vnl_matrix<T>& U, vnl_matrix<T>& K);

template <typename T>
void ComputeGaussianKernel(const vnl_matrix<T>& model,
                           const vnl_matrix<T>& ctrl_pts, vnl_matrix<T>& G,
                           vnl_matrix<T>& K, T beta);


template <typename T>
void GaussianAffinityMatrix(const T* A, const T* B, int m, int n, int dim,
                            T scale, T* dist) {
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

}  // namespace internal

// TODO: add one more version when the model is same as ctrl_pts
// reference:  Landmark-based Image Analysis, Karl Rohr, p195
//
// Reads the rows of model and ctrl_pts in place (vnl_matrix stores each row
// contiguously) rather than copying two vnl_vectors per pair, which made this
// 4-6 times slower with the same results.
template <typename T>
void ComputeTPSKernel(const vnl_matrix<T>& model, const vnl_matrix<T>& ctrl_pts,
                      vnl_matrix<T>& U, vnl_matrix<T>& K) {
  const int m = model.rows();
  const int n = ctrl_pts.rows();
  const int d = ctrl_pts.cols();
  // asssert(model.cols()==d==(2|3));
  K.set_size(n, n);
  K.fill(0);
  U.set_size(m, n);
  U.fill(0);

  const T* x = model.data_block();
  const T* c = ctrl_pts.data_block();
  for (int i = 0; i < m; ++i) {
    for (int j = 0; j < n; ++j) {
      U(i, j) = internal::TpsBasis(internal::SquaredDistance(x + i * d, c + j * d, d), d);
    }
  }
  for (int i = 0; i < n; ++i) {
    for (int j = i + 1; j < n; ++j) {
      K(i, j) = K(j, i) =
          internal::TpsBasis(internal::SquaredDistance(c + i * d, c + j * d, d), d);
    }
  }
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
void ComputeGaussianKernel(const vnl_matrix<T>& model,
                           const vnl_matrix<T>& ctrl_pts, vnl_matrix<T>& G,
                           vnl_matrix<T>& K, T lambda) {
  int m, n, d;
  m = model.rows();
  n = ctrl_pts.rows();
  d = ctrl_pts.cols();
  // asssert(model.cols()==d);
  // assert(lambda>0);

  G.set_size(m, n);
  GaussianAffinityMatrix(model.data_block(), ctrl_pts.data_block(), m, n, d,
                         lambda, G.data_block());

  if (model == ctrl_pts) {
    K = G;
  } else {
    K.set_size(n, n);
    GaussianAffinityMatrix(ctrl_pts.data_block(), ctrl_pts.data_block(), n, n,
                           d, lambda, K.data_block());
  }
}

}  // namespace gmmreg

#endif // GMMREG_UTILS_RBF_UTILS_H_
