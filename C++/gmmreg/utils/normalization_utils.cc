#include "gmmreg/utils/normalization_utils.h"

#include <cmath>

namespace gmmreg {

void Normalize(PointSet<double>& x, Vector<double>& centroid, double& scale) {
  const Eigen::Index n = x.rows(), d = x.cols();
  if (n == 0) return;
  centroid.setZero(d);
  for (Eigen::Index i = 0; i < n; ++i) {
    for (Eigen::Index k = 0; k < d; ++k) centroid[k] += x(i, k);
  }
  for (Eigen::Index k = 0; k < d; ++k) centroid[k] /= n;

  double sum_of_squares = 0;
  for (Eigen::Index i = 0; i < n; ++i) {
    for (Eigen::Index k = 0; k < d; ++k) {
      x(i, k) -= centroid[k];
      sum_of_squares += x(i, k) * x(i, k);
    }
  }
  scale = std::sqrt(sum_of_squares) / std::sqrt(static_cast<double>(n));
  x *= 1 / scale;
}

void Denormalize(PointSet<double>& x, const Vector<double>& centroid, double scale) {
  for (Eigen::Index i = 0; i < x.rows(); ++i) {
    for (Eigen::Index k = 0; k < x.cols(); ++k) x(i, k) = x(i, k) * scale + centroid[k];
  }
}

}  // namespace gmmreg
