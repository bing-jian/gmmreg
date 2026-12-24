#ifndef GMMREG_UTILS_GRID_KERNEL_H_
#define GMMREG_UTILS_GRID_KERNEL_H_

// A vectorized inner loop for HashGrid (hash_grid.h), compiled for AVX2 and
// FMA in grid_kernel_avx2.cc and used only on CPUs that have them. The rest
// of gmmreg is built for SSE4.2, where the vectorized loop is slower than
// HashGrid's scalar one. Each kernel comes in double and in single precision
// (8 lanes instead of 4, about 2.5x faster at large scales, with relative
// errors near 1e-7 instead of 1e-15).

namespace gmmreg {

/// Adds, over points k in [begin, end) of a set stored as coordinate arrays
/// px, py (and pz in 3D), the Gaussian terms c = exp(-|a - p_k|^2 * inv_h2)
/// of the points with |a - p_k|^2 < r2: *s += sum c and
/// g[d] -= 2 * sum c * (a[d] - p_k[d]). pz is not read in 2D.
using GridRunKernel = void (*)(const double* px, const double* py,
                               const double* pz, int begin, int end,
                               const double* a, double r2, double inv_h2,
                               double* s, double* g);
/// The same in single precision: coordinates, exp and per-run sums in float;
/// the caller's sums *s and g stay double.
using GridRunKernelFloat = void (*)(const float* px, const float* py,
                                    const float* pz, int begin, int end,
                                    const float* a, float r2, float inv_h2,
                                    double* s, double* g);

#if defined(GMMREG_HAVE_AVX2_KERNEL)
void GridRunAvx2Dim2(const double* px, const double* py, const double* pz,
                     int begin, int end, const double* a, double r2,
                     double inv_h2, double* s, double* g);
void GridRunAvx2Dim3(const double* px, const double* py, const double* pz,
                     int begin, int end, const double* a, double r2,
                     double inv_h2, double* s, double* g);
void GridRunAvx2FloatDim2(const float* px, const float* py, const float* pz,
                          int begin, int end, const float* a, float r2,
                          float inv_h2, double* s, double* g);
void GridRunAvx2FloatDim3(const float* px, const float* py, const float* pz,
                          int begin, int end, const float* a, float r2,
                          float inv_h2, double* s, double* g);
// The kernels' exp, for x <= 0; for tests. Call only if SimdGridRunKernel
// returns a kernel.
double ExpNonPositiveAvx2(double x);
float ExpNonPositiveAvx2Float(float x);
#endif

/// True if this build has the AVX2 kernels and the CPU has AVX2 and FMA.
inline bool HaveSimdGridKernels() {
#if defined(GMMREG_HAVE_AVX2_KERNEL)
  static const bool kSupported =
      __builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma");
  return kSupported;
#else
  return false;
#endif
}

/// The double AVX2 kernel for `dim` (2 or 3), or nullptr if
/// !HaveSimdGridKernels().
inline GridRunKernel SimdGridRunKernel(int dim) {
#if defined(GMMREG_HAVE_AVX2_KERNEL)
  if (HaveSimdGridKernels()) {
    if (dim == 2) return GridRunAvx2Dim2;
    if (dim == 3) return GridRunAvx2Dim3;
  }
#else
  (void)dim;
#endif
  return nullptr;
}

/// The single-precision AVX2 kernel for `dim` (2 or 3), or nullptr if
/// !HaveSimdGridKernels().
inline GridRunKernelFloat SimdGridRunKernelFloat(int dim) {
#if defined(GMMREG_HAVE_AVX2_KERNEL)
  if (HaveSimdGridKernels()) {
    if (dim == 2) return GridRunAvx2FloatDim2;
    if (dim == 3) return GridRunAvx2FloatDim3;
  }
#else
  (void)dim;
#endif
  return nullptr;
}

}  // namespace gmmreg

#endif  // GMMREG_UTILS_GRID_KERNEL_H_
