#ifndef GMMREG_UTILS_GAUSS_TRANSFORM_H_
#define GMMREG_UTILS_GAUSS_TRANSFORM_H_

#include <vnl/vnl_matrix.h>
#include <vnl/vnl_vector.h>

#include "eigen_types.h"

namespace gmmreg {

template <typename T>
T GaussTransform(const vnl_matrix<T>& A, const vnl_matrix<T>& B, T scale);

template <typename T>
T GaussTransform(const vnl_matrix<T>& A, const vnl_matrix<T>& B, T scale,
                 vnl_matrix<T>& gradient);

// The same sums for Eigen point sets (one point per row). The gradient is
// resized to A's shape.
template <typename DerivedA, typename DerivedB>
typename DerivedA::Scalar GaussTransform(const Eigen::MatrixBase<DerivedA>& A,
                                         const Eigen::MatrixBase<DerivedB>& B,
                                         typename DerivedA::Scalar scale);

template <typename DerivedA, typename DerivedB>
typename DerivedA::Scalar GaussTransform(
    const Eigen::MatrixBase<DerivedA>& A, const Eigen::MatrixBase<DerivedB>& B,
    typename DerivedA::Scalar scale,
    PointSet<typename DerivedA::Scalar>& gradient);

}  // namespace gmmreg

#include "gauss_transform.cc"

#endif // GMMREG_UTILS_GAUSS_TRANSFORM_H_
