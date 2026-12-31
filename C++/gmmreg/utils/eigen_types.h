#ifndef GMMREG_UTILS_EIGEN_TYPES_H_
#define GMMREG_UTILS_EIGEN_TYPES_H_

// Matrix types for the move from vnl to Eigen.
//
// The build defines EIGEN_DONT_PARALLELIZE: Eigen's OpenMP matrix product
// blocks the work differently with one thread than with several, so its
// results would change with OMP_NUM_THREADS. gmmreg keeps results independent
// of the thread count (see #28) and parallelizes its own loops instead.

#include <Eigen/Core>

namespace gmmreg {

// A set of points, one per row, with each point's coordinates contiguous: the
// layout of vnl_matrix, of the data files and of the Gauss transform kernels.
template <typename T>
using PointSet = Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;

template <typename T>
using Vector = Eigen::Matrix<T, Eigen::Dynamic, 1>;

// Any other dense matrix (kernels, bases), in Eigen's default column-major
// storage.
template <typename T>
using DenseMatrix = Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic>;

// The rows of an Eigen matrix as one contiguous row-major array, for kernels
// that index point i, coordinate k at data()[i * cols + k]. Views the matrix's
// own storage when it is already laid out that way (a PointSet, or a map of
// one), and copies it otherwise.
template <typename Derived>
class ContiguousRows {
 public:
  using Scalar = typename Derived::Scalar;

  explicit ContiguousRows(const Eigen::MatrixBase<Derived>& m) : rows_(m.rows()), cols_(m.cols()) {
    if constexpr (bool(Derived::Flags & Eigen::DirectAccessBit) && bool(Derived::IsRowMajor)) {
      if (m.innerStride() == 1 && (m.rows() <= 1 || m.outerStride() == m.cols())) {
        data_ = m.derived().data();
        return;
      }
    }
    copy_ = m;
    data_ = copy_.data();
  }
  ContiguousRows(const ContiguousRows&) = delete;
  ContiguousRows& operator=(const ContiguousRows&) = delete;

  const Scalar* data() const { return data_; }
  int rows() const { return static_cast<int>(rows_); }
  int cols() const { return static_cast<int>(cols_); }
  bool copied() const { return copy_.size() > 0; }

 private:
  Eigen::Index rows_, cols_;
  PointSet<Scalar> copy_;
  const Scalar* data_ = nullptr;
};

// The elements of a vector as the rows of a point set with `cols` columns, as
// the optimizers lay out their parameters.
template <typename T>
Eigen::Map<const PointSet<T>> AsPointSet(const Vector<T>& v, int cols) {
  return Eigen::Map<const PointSet<T>>(v.data(), v.size() / cols, cols);
}

template <typename T>
Eigen::Map<PointSet<T>> AsPointSet(Vector<T>& v, int cols) {
  return Eigen::Map<PointSet<T>>(v.data(), v.size() / cols, cols);
}

}  // namespace gmmreg

#endif  // GMMREG_UTILS_EIGEN_TYPES_H_
