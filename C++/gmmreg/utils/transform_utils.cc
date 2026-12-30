#include "gmmreg/utils/transform_utils.h"

#include <algorithm>
#include <cmath>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

namespace gmmreg {

PointSet<double> RelativeTransform(const PointSet<double>& T_src, const PointSet<double>& T_tgt) {
  const PointSet<double> R_src = T_src.topLeftCorner(3, 3);
  const PointSet<double> R_tgt = T_tgt.topLeftCorner(3, 3);
  const Vector<double> t_src = T_src.col(3).head(3);
  const Vector<double> t_tgt = T_tgt.col(3).head(3);

  const PointSet<double> R_rel = R_tgt.transpose() * R_src;
  const Vector<double> t_rel = R_tgt.transpose() * (t_src - t_tgt);

  PointSet<double> T = PointSet<double>::Identity(4, 4);
  T.topLeftCorner(3, 3) = R_rel;
  T.col(3).head(3) = t_rel;
  return T;
}

double RotationErrorDeg(const PointSet<double>& T_est, const PointSet<double>& T_ref) {
  const PointSet<double> R_est = T_est.topLeftCorner(3, 3);
  const PointSet<double> R_ref = T_ref.topLeftCorner(3, 3);
  const PointSet<double> R = R_ref.transpose() * R_est;
  double cos_theta = (R(0, 0) + R(1, 1) + R(2, 2) - 1.0) * 0.5;
  cos_theta = std::max(-1.0, std::min(1.0, cos_theta));
  return std::acos(cos_theta) * 180.0 / M_PI;
}

double RotationMagnitudeDeg(const PointSet<double>& T) {
  const PointSet<double> R = T.topLeftCorner(3, 3);
  double cos_theta = (R(0, 0) + R(1, 1) + R(2, 2) - 1.0) * 0.5;
  cos_theta = std::max(-1.0, std::min(1.0, cos_theta));
  return std::acos(cos_theta) * 180.0 / M_PI;
}

}  // namespace gmmreg
