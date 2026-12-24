// The AVX2/FMA build of HashGrid's inner loop (see grid_kernel.h). This file
// alone is compiled with -mavx2 -mfma, so it defines nothing that another
// file could also define: no templates or inline functions with external
// linkage, which the linker might otherwise pick for code that runs on CPUs
// without AVX2.

#include <cstdint>
#include <cstring>

#include "gmmreg/utils/grid_kernel.h"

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

// The same in single precision, for the float kernel: a degree-7 polynomial
// (truncation error below 1e-8) and two fused multiply-adds for x - k ln2
// (written as x - k*hi - k*lo, -ffast-math folds hi + lo back into one
// constant). Relative error against std::exp at the same float x is below
// 2e-7 (hash_grid_test).
inline float ExpNonPositive(float x) {
  x = x < -87.0f ? -87.0f : x;
  const float kf = __builtin_floorf(x * 1.44269504f + 0.5f);
  float r = __builtin_fmaf(kf, -0.693145751953125f, x);
  r = __builtin_fmaf(kf, -1.428606765330187e-06f, r);
  float p = 1.0f / 5040.0f;
  p = p * r + 1.0f / 720.0f;
  p = p * r + 1.0f / 120.0f;
  p = p * r + 1.0f / 24.0f;
  p = p * r + 1.0f / 6.0f;
  p = p * r + 0.5f;
  p = p * r + 1.0f;
  p = p * r + 1.0f;
  const std::int32_t bits = (std::int32_t(kf) + 127) << 23;
  float scale;
  std::memcpy(&scale, &bits, sizeof scale);
  return p * scale;
}

// No branch on the cutoff: terms outside it are computed and multiplied
// by zero, so the loop vectorizes. In float, the per-run sums are float and
// are added to the caller's double sums.
template <typename F, int dim>
inline void Run(const F* px, const F* py, const F* pz, int begin, int end,
                const F* a, F r2, F inv_h2, double* s, double* g) {
  const F a0 = a[0], a1 = a[1], a2 = dim == 3 ? a[2] : F(0);
  F s0 = 0, g0 = 0, g1 = 0, g2 = 0;
#pragma omp simd reduction(+ : s0, g0, g1, g2)
  for (int k = begin; k < end; ++k) {
    const F d0 = a0 - px[k], d1 = a1 - py[k];
    const F d2 = dim == 3 ? a2 - pz[k] : F(0);
    const F dist2 = d0 * d0 + d1 * d1 + d2 * d2;
    const F c = dist2 < r2 ? ExpNonPositive(-dist2 * inv_h2) : F(0);
    s0 += c;
    g0 += c * d0;
    g1 += c * d1;
    g2 += c * d2;
  }
  *s += s0;
  g[0] -= 2.0 * g0;
  g[1] -= 2.0 * g1;
  if (dim == 3) g[2] -= 2.0 * g2;
}

}  // namespace

void GridRunAvx2Dim2(const double* px, const double* py, const double* pz,
                     int begin, int end, const double* a, double r2,
                     double inv_h2, double* s, double* g) {
  Run<double, 2>(px, py, pz, begin, end, a, r2, inv_h2, s, g);
}

void GridRunAvx2Dim3(const double* px, const double* py, const double* pz,
                     int begin, int end, const double* a, double r2,
                     double inv_h2, double* s, double* g) {
  Run<double, 3>(px, py, pz, begin, end, a, r2, inv_h2, s, g);
}

void GridRunAvx2FloatDim2(const float* px, const float* py, const float* pz,
                          int begin, int end, const float* a, float r2,
                          float inv_h2, double* s, double* g) {
  Run<float, 2>(px, py, pz, begin, end, a, r2, inv_h2, s, g);
}

void GridRunAvx2FloatDim3(const float* px, const float* py, const float* pz,
                          int begin, int end, const float* a, float r2,
                          float inv_h2, double* s, double* g) {
  Run<float, 3>(px, py, pz, begin, end, a, r2, inv_h2, s, g);
}

// For hash_grid_test only.
double ExpNonPositiveAvx2(double x) { return ExpNonPositive(x); }
float ExpNonPositiveAvx2Float(float x) { return ExpNonPositive(x); }

}  // namespace gmmreg

#endif  // GMMREG_HAVE_AVX2_KERNEL
