#ifndef GMMREG_UTILS_VNL_EIGEN_H_
#define GMMREG_UTILS_VNL_EIGEN_H_

// Bridges between vnl and Eigen while the code moves from one to the other.
// vnl_matrix stores rows contiguously, so a row-major Eigen map views its
// storage without copying. Delete this header once vnl is gone.

#include <vnl/vnl_matrix.h>
#include <vnl/vnl_vector.h>

#include "gmmreg/utils/eigen_types.h"

namespace gmmreg {

template <typename T>
Eigen::Map<const PointSet<T>> AsEigen(const vnl_matrix<T>& m) {
  return Eigen::Map<const PointSet<T>>(m.data_block(), m.rows(), m.cols());
}

template <typename T>
Eigen::Map<PointSet<T>> AsEigen(vnl_matrix<T>& m) {
  return Eigen::Map<PointSet<T>>(m.data_block(), m.rows(), m.cols());
}

// The elements of a vector as the rows of a point set with `cols` columns, as
// the optimizers lay out their parameters.
template <typename T>
Eigen::Map<const PointSet<T>> AsPointSet(const vnl_vector<T>& v, int cols) {
  return Eigen::Map<const PointSet<T>>(v.data_block(), v.size() / cols, cols);
}

template <typename T>
Eigen::Map<PointSet<T>> AsPointSet(vnl_vector<T>& v, int cols) {
  return Eigen::Map<PointSet<T>>(v.data_block(), v.size() / cols, cols);
}

// Resizes `out` to the shape of `m` and copies `m` into it.
template <typename Derived>
void CopyToVnl(const Eigen::MatrixBase<Derived>& m, vnl_matrix<typename Derived::Scalar>& out) {
  out.set_size(m.rows(), m.cols());
  AsEigen(out) = m;
}

}  // namespace gmmreg

#endif  // GMMREG_UTILS_VNL_EIGEN_H_
