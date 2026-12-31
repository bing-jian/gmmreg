#ifndef GMMREG_UTILS_NORMALIZATION_UTILS_H_
#define GMMREG_UTILS_NORMALIZATION_UTILS_H_

#include "gmmreg/utils/eigen_types.h"

namespace gmmreg {

// Centers the points on their centroid and divides them by `scale`, their RMS
// distance from it. Leaves an empty set alone.
//
// Every registration starts here, and the TPS and GRBF methods amplify
// differences in the last bits of their input. So the sums are added in index
// order, and normalization_utils.cc is compiled without -ffast-math, which
// would let the compiler reorder them.
void Normalize(PointSet<double>& x, Vector<double>& centroid, double& scale);

// The inverse: x * scale + centroid.
void Denormalize(PointSet<double>& x, const Vector<double>& centroid, double scale);

}  // namespace gmmreg

#endif  // GMMREG_UTILS_NORMALIZATION_UTILS_H_
