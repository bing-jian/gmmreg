#ifndef GMMREG_UTILS_TRANSFORM_UTILS_H_
#define GMMREG_UTILS_TRANSFORM_UTILS_H_

#include "gmmreg/utils/eigen_types.h"

namespace gmmreg {

// Relative rigid transform T_tgt^{-1} * T_src.
// Both inputs are (d+1)×(d+1) homogeneous matrices with orthonormal R block.
// Uses R^{-1} = R^T (no general matrix inverse needed).
PointSet<double> RelativeTransform(const PointSet<double>& T_src, const PointSet<double>& T_tgt);

// Geodesic rotation error in degrees between two 4×4 rigid transforms.
// Returns arccos((trace(R_ref^T * R_est) - 1) / 2) in degrees.
double RotationErrorDeg(const PointSet<double>& T_est, const PointSet<double>& T_ref);

// Rotation magnitude (geodesic distance from identity) of a 4×4 rigid
// transform in degrees.
double RotationMagnitudeDeg(const PointSet<double>& T);

}  // namespace gmmreg

#endif  // GMMREG_UTILS_TRANSFORM_UTILS_H_
