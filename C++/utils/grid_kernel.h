#ifndef GMMREG_UTILS_GRID_KERNEL_H_
#define GMMREG_UTILS_GRID_KERNEL_H_

// A vectorized inner loop for HashGrid (hash_grid.h), compiled for AVX2 and
// FMA in grid_kernel_avx2.cc and used only on CPUs that have them. The rest
// of gmmreg is built for SSE4.2, where the vectorized loop is slower than
// HashGrid's scalar one.

namespace gmmreg {

/// Adds, over points k in [begin, end) of a set stored as coordinate arrays
/// px, py (and pz in 3D), the Gaussian terms c = exp(-|a - p_k|^2 * inv_h2)
/// of the points with |a - p_k|^2 < r2: *s += sum c and
/// g[d] -= 2 * sum c * (a[d] - p_k[d]). pz is not read in 2D.
using GridRunKernel = void (*)(const double* px, const double* py,
                               const double* pz, int begin, int end,
                               const double* a, double r2, double inv_h2,
                               double* s, double* g);

#if defined(GMMREG_HAVE_AVX2_KERNEL)
void GridRunAvx2Dim2(const double* px, const double* py, const double* pz,
                     int begin, int end, const double* a, double r2,
                     double inv_h2, double* s, double* g);
void GridRunAvx2Dim3(const double* px, const double* py, const double* pz,
                     int begin, int end, const double* a, double r2,
                     double inv_h2, double* s, double* g);
// The kernel's exp, for x <= 0; for tests. Call only if SimdGridRunKernel
// returns a kernel.
double ExpNonPositiveAvx2(double x);
#endif

/// The AVX2 kernel for `dim` (2 or 3), or nullptr if this build has none or
/// the CPU lacks AVX2 or FMA.
inline GridRunKernel SimdGridRunKernel(int dim) {
#if defined(GMMREG_HAVE_AVX2_KERNEL)
  static const bool supported =
      __builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma");
  if (supported) {
    if (dim == 2) return GridRunAvx2Dim2;
    if (dim == 3) return GridRunAvx2Dim3;
  }
#else
  (void)dim;
#endif
  return nullptr;
}

}  // namespace gmmreg

#endif  // GMMREG_UTILS_GRID_KERNEL_H_
