// The AVX2/FMA build of HashGrid's inner loop (see grid_kernel.h). This file
// alone is compiled with -mavx2 -mfma, so it defines nothing that another
// file could also define: no templates or inline functions with external
// linkage, which the linker might otherwise pick for code that runs on CPUs
// without AVX2.

#include <cstdint>
#include <cstring>

#include "grid_kernel.h"

#if defined(GMMREG_HAVE_AVX2_KERNEL)

namespace gmmreg {
namespace {

// exp(x) for x <= 0, inlined so that the loop below vectorizes (glibc's
// scalar exp would be a call per term). x is clamped at -87, where
// exp(x) < 2e-38; the kernel only keeps terms with x > -9.2, the cutoff.
// x = k ln2 + r with |r| <= ln2 / 2 (ln2 split in two), a degree-13 Taylor
// polynomial for exp(r) (truncation error below 1e-17), and 2^k built as a
// float (k >= -126) so that all integer work is 32-bit. Relative error
// against std::exp is below 1e-15 (grid_kernel_test). Rounds with floor:
// the add-and-subtract-1.5*2^52 trick is folded away by -ffast-math.
inline double ExpNonPositive(double x) {
  x = x < -87.0 ? -87.0 : x;
  const double kd = __builtin_floor(x * 1.4426950408889634 + 0.5);
  const double r = (x - kd * 0.6931471803691238) - kd * 1.9082149292705877e-10;
  double p = 1.0 / 6227020800.0;
  p = p * r + 1.0 / 479001600.0;
  p = p * r + 1.0 / 39916800.0;
  p = p * r + 1.0 / 3628800.0;
  p = p * r + 1.0 / 362880.0;
  p = p * r + 1.0 / 40320.0;
  p = p * r + 1.0 / 5040.0;
  p = p * r + 1.0 / 720.0;
  p = p * r + 1.0 / 120.0;
  p = p * r + 1.0 / 24.0;
  p = p * r + 1.0 / 6.0;
  p = p * r + 0.5;
  p = p * r + 1.0;
  p = p * r + 1.0;
  const std::int32_t bits = (std::int32_t(kd) + 127) << 23;
  float scale;
  std::memcpy(&scale, &bits, sizeof scale);
  return p * double(scale);
}

// No branch on the cutoff: terms outside it are computed and multiplied
// by zero, so the loop vectorizes.
template <int dim>
inline void Run(const double* px, const double* py, const double* pz,
                int begin, int end, const double* a, double r2, double inv_h2,
                double* s, double* g) {
  const double a0 = a[0], a1 = a[1], a2 = dim == 3 ? a[2] : 0.0;
  double s0 = 0, g0 = 0, g1 = 0, g2 = 0;
#pragma omp simd reduction(+ : s0, g0, g1, g2)
  for (int k = begin; k < end; ++k) {
    const double d0 = a0 - px[k], d1 = a1 - py[k];
    const double d2 = dim == 3 ? a2 - pz[k] : 0.0;
    const double dist2 = d0 * d0 + d1 * d1 + d2 * d2;
    const double c = dist2 < r2 ? ExpNonPositive(-dist2 * inv_h2) : 0.0;
    s0 += c;
    g0 += c * d0;
    g1 += c * d1;
    g2 += c * d2;
  }
  *s += s0;
  g[0] -= 2 * g0;
  g[1] -= 2 * g1;
  if (dim == 3) g[2] -= 2 * g2;
}

}  // namespace

void GridRunAvx2Dim2(const double* px, const double* py, const double* pz,
                     int begin, int end, const double* a, double r2,
                     double inv_h2, double* s, double* g) {
  Run<2>(px, py, pz, begin, end, a, r2, inv_h2, s, g);
}

void GridRunAvx2Dim3(const double* px, const double* py, const double* pz,
                     int begin, int end, const double* a, double r2,
                     double inv_h2, double* s, double* g) {
  Run<3>(px, py, pz, begin, end, a, r2, inv_h2, s, g);
}

// For grid_kernel_test only.
double ExpNonPositiveAvx2(double x) { return ExpNonPositive(x); }

}  // namespace gmmreg

#endif  // GMMREG_HAVE_AVX2_KERNEL
