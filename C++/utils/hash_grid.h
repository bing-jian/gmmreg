#ifndef HASH_GRID_H_
#define HASH_GRID_H_

// Cutoff Gauss transform on a uniform grid, for 2D and 3D point sets.
//
// Computes the same sum as FastGaussTransform (fgt_utils.h): the Gaussian
// terms of all (moving, fixed) pairs within the cutoff radius
// scale * DEFAULT_EPSILON_COEFF. The grid's cells are at least as wide as the
// cutoff, so a query point's neighbors lie in its own cell or an adjacent
// one, and fixed points are counting-sorted by cell, so each row of cells is
// one contiguous run of memory (stored per coordinate, so that the AVX2
// kernels of grid_kernel.h can vectorize over it; the single-precision one
// reads a float copy, relative to the grid's corner). That makes the scan
// cheap when many pairs fall inside the cutoff (large scales), where the k-d
// tree's traversal costs more than the exact O(mn) sum. At small scales the
// k-d tree prunes better; see UseHashGrid.

#include <vnl/vnl_matrix.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <type_traits>
#include <vector>

#include "fgt_utils.h"
#include "grid_kernel.h"

namespace gmmreg {

/// Above this fraction of (moving, fixed) pairs within the cutoff radius, the
/// hash grid is faster than the k-d tree. bench_gauss_transform on the
/// full-resolution dragon scans (41,841 x 34,836 points): the grid is 2.9x
/// faster than the k-d tree at 66% of pairs, 1.4x at 13%, and even at 2%;
/// at 0.3% and below they take about the same time. It is also 2x faster
/// than the exact sum at 66%, so it replaces the exact sum too.
const double DEFAULT_GRID_PAIR_FRACTION = 0.01;

// True unless `v` is infinite or NaN. Reads the exponent bits because gmmreg
// builds with -ffast-math, under which std::isfinite and NaN comparisons may
// be folded to "finite".
inline bool IsFiniteBits(double v) {
  std::uint64_t bits;
  std::memcpy(&bits, &v, sizeof bits);
  return ((bits >> 52) & 0x7ff) != 0x7ff;
}

template <typename T>
class HashGrid {
 public:
  /// Builds the grid on `fixed` (n x 2 or n x 3) for cells of side at least
  /// `cutoff`. If that would make more than 4n + 64 cells, cells are widened
  /// until it does not: still correct, with more candidates per query.
  /// Returns false, leaving the grid empty, if the dimension is not 2 or 3,
  /// `cutoff` is not positive and finite, or a coordinate is not finite.
  /// Finiteness is checked bitwise: gmmreg builds with -ffast-math.
  bool Build(const vnl_matrix<T>& fixed, T cutoff) {
    const bool use_simd = use_simd_, single = single_precision_;
    *this = HashGrid();
    use_simd_ = use_simd;
    single_precision_ = single;
    const int n = fixed.rows(), dim = fixed.cols();
    if ((dim != 2 && dim != 3) || !IsFiniteBits(cutoff) || cutoff <= 0) {
      return false;
    }
    const T* B = fixed.data_block();
    T lo[3] = {0, 0, 0}, hi[3] = {0, 0, 0};
    for (int i = 0; i < n; ++i) {
      for (int d = 0; d < dim; ++d) {
        const T v = B[i * dim + d];
        if (!IsFiniteBits(v)) return false;
        if (i == 0 || v < lo[d]) lo[d] = v;
        if (i == 0 || v > hi[d]) hi[d] = v;
      }
    }
    T h = cutoff;
    const double max_cells = 4.0 * n + 64;
    double cells[3];
    // The extents are finite, so widening reaches the cap well within 400
    // rounds (1.25^400 ~ 1e38); the bound only guards against surprises.
    bool fits = false;
    for (int round = 0; round < 400 && !fits; ++round) {
      double total = 1;
      for (int d = 0; d < 3; ++d) {
        cells[d] = d < dim ? std::floor(double(hi[d] - lo[d]) / h) + 1 : 1;
        total *= cells[d];
      }
      fits = total <= max_cells;
      if (!fits) h *= T(1.25);
    }
    if (!fits) return false;
    dim_ = dim;
    n_ = n;
    h_ = h;
    for (int d = 0; d < 3; ++d) {
      lo_[d] = lo[d];
      dims_[d] = int(cells[d]);
    }
    const int ncells = dims_[0] * dims_[1] * dims_[2];
    std::vector<int> cell_of(n);
    cell_start_.assign(ncells + 1, 0);
    for (int i = 0; i < n; ++i) {
      int c[3] = {0, 0, 0};
      for (int d = 0; d < dim; ++d) {
        c[d] = std::min(dims_[d] - 1, int((B[i * dim + d] - lo_[d]) / h_));
      }
      cell_of[i] = (c[2] * dims_[1] + c[1]) * dims_[0] + c[0];
      ++cell_start_[cell_of[i] + 1];
    }
    for (int c = 0; c < ncells; ++c) cell_start_[c + 1] += cell_start_[c];
    std::vector<int> next(cell_start_.begin(), cell_start_.end() - 1);
    pts_.resize(size_t(n) * dim);
    for (int i = 0; i < n; ++i) {
      const int k = next[cell_of[i]]++;
      for (int d = 0; d < dim; ++d) pts_[size_t(d) * n + k] = B[i * dim + d];
    }
    if (use_simd_ && single_precision_ && HaveSimdGridKernels()) {
      // Relative to the corner, so that float precision follows the grid's
      // extent, not the distance from the origin.
      fpts_.resize(pts_.size());
      for (int d = 0; d < dim; ++d) {
        for (int k = 0; k < n; ++k) {
          fpts_[size_t(d) * n + k] = float(pts_[size_t(d) * n + k] - lo_[d]);
        }
      }
    }
    return true;
  }

  /// Whether CutoffGaussTransform may use the AVX2 kernel (grid_kernel.h)
  /// when the CPU has it; on by default. Off forces the scalar loop.
  void set_use_simd(bool use_simd) { use_simd_ = use_simd; }

  /// Whether that kernel may run in single precision: about 2.5x faster at
  /// large scales, with relative errors near 1e-7 in the cost and 1e-6 in
  /// the gradient (against 1e-15). Off by default. Takes effect at the next
  /// Build, which makes the float copy of the points.
  void set_single_precision(bool single) { single_precision_ = single; }

  int dim() const { return dim_; }
  int size() const { return n_; }
  T cell_size() const { return h_; }

  /// Cutoff Gauss transform of `moving` against the grid's points at `scale`,
  /// with the cost and gradient scaled as FastGaussTransform's. `scale` must
  /// not exceed the cutoff the grid was built for divided by
  /// DEFAULT_EPSILON_COEFF (it may be smaller). `gradient` must be m x dim.
  /// Per-row sums are added in index order, so the result does not depend on
  /// the number of OpenMP threads.
  T CutoffGaussTransform(const vnl_matrix<T>& moving, T scale,
                         vnl_matrix<T>& gradient) const {
    if (n_ == 0) {  // empty, or Build failed
      gradient.fill(T(0));
      return 0;
    }
    // The dimension is a template parameter so the inner loops unroll.
    return dim_ == 2 ? Sum<2>(moving, scale, gradient)
                     : Sum<3>(moving, scale, gradient);
  }

 private:
  template <int dim>
  T Sum(const vnl_matrix<T>& moving, T scale, vnl_matrix<T>& gradient) const {
    const int m = moving.rows();
    T* grad = gradient.data_block();
    for (int i = 0; i < m * dim; ++i) grad[i] = 0;
    if (m == 0 || n_ == 0) return 0;
    const T* A = moving.data_block();
    const T cutoff = scale * DEFAULT_EPSILON_COEFF, r2 = cutoff * cutoff;
    const T inv_h2 = T(1) / (scale * scale);
    std::vector<T> row_sum(m, T(0));
    const bool simd = use_simd_ && std::is_same<T, double>::value;
    const GridRunKernelFloat kernel_float =
        simd && !fpts_.empty() ? SimdGridRunKernelFloat(dim) : nullptr;
    const GridRunKernel kernel =
        simd && !kernel_float ? SimdGridRunKernel(dim) : nullptr;
    const float* fx = fpts_.data();
    const float* fy = fx + n_;
    const float* fz = dim == 3 ? fy + n_ : nullptr;
    const T* px = pts_.data();
    const T* py = px + n_;
    const T* pz = dim == 3 ? py + n_ : nullptr;
    #pragma omp parallel for
    for (int j = 0; j < m; ++j) {
      const T* a = &A[j * dim];
      int lo_c[3] = {0, 0, 0}, hi_c[3] = {0, 0, 0};
      bool empty = false;
      for (int d = 0; d < dim; ++d) {
        if (!IsFiniteBits(a[d])) {
          empty = true;
          break;
        }
        // Cells overlapping [a - cutoff, a + cutoff] along axis d, clamped
        // to the grid before converting to int.
        const T lo_u = std::floor((a[d] - cutoff - lo_[d]) / h_);
        const T hi_u = std::floor((a[d] + cutoff - lo_[d]) / h_);
        if (hi_u < 0 || lo_u > T(dims_[d] - 1)) {
          empty = true;  // outside the grid
          break;
        }
        lo_c[d] = lo_u < 0 ? 0 : int(lo_u);
        hi_c[d] = hi_u > T(dims_[d] - 1) ? dims_[d] - 1 : int(hi_u);
      }
      if (empty) continue;
      T g[3] = {0, 0, 0}, s = 0;
      float af[3] = {0, 0, 0};
      if (kernel_float) {
        for (int d = 0; d < dim; ++d) af[d] = float(a[d] - lo_[d]);
      }
      for (int cz = lo_c[2]; cz <= hi_c[2]; ++cz) {
        for (int cy = lo_c[1]; cy <= hi_c[1]; ++cy) {
          // Cells lo_c[0]..hi_c[0] of one row are adjacent in pts_.
          const int row = (cz * dims_[1] + cy) * dims_[0];
          const int begin = cell_start_[row + lo_c[0]];
          const int end = cell_start_[row + hi_c[0] + 1];
          if (kernel_float) {
            // As below, only reached with T = double.
            kernel_float(fx, fy, fz, begin, end, af, float(r2), float(inv_h2),
                         reinterpret_cast<double*>(&s),
                         reinterpret_cast<double*>(g));
            continue;
          }
          if (kernel) {
            // Only reached with T = double; the casts are no-ops then.
            kernel(reinterpret_cast<const double*>(px),
                   reinterpret_cast<const double*>(py),
                   reinterpret_cast<const double*>(pz), begin, end,
                   reinterpret_cast<const double*>(a), double(r2),
                   double(inv_h2), reinterpret_cast<double*>(&s),
                   reinterpret_cast<double*>(g));
            continue;
          }
          for (int k = begin; k < end; ++k) {
            const T p[3] = {px[k], py[k], dim == 3 ? pz[k] : T(0)};
            T diff[3] = {0, 0, 0}, dist2 = 0;
            for (int d = 0; d < dim; ++d) {
              diff[d] = a[d] - p[d];
              dist2 += diff[d] * diff[d];
            }
            if (dist2 >= r2) continue;  // same strict test as nanoflann
            const T c = std::exp(-dist2 * inv_h2);
            for (int d = 0; d < dim; ++d) g[d] -= c * 2 * diff[d];
            s += c;
          }
        }
      }
      for (int d = 0; d < dim; ++d) grad[j * dim + d] = g[d];
      row_sum[j] = s;
    }
    T cross_term = 0;
    for (int j = 0; j < m; ++j) cross_term += row_sum[j];
    const T mn = T(m) * T(n_);
    const T grad_scale = T(1) / (scale * scale * mn);
    for (int i = 0; i < m * dim; ++i) grad[i] *= grad_scale;
    return cross_term / mn;
  }

  int dim_ = 0, n_ = 0;
  T h_ = 0, lo_[3] = {0, 0, 0};
  int dims_[3] = {1, 1, 1};
  std::vector<int> cell_start_;  // ncells + 1 offsets into pts_ (in points)
  std::vector<T> pts_;  // fixed points sorted by cell: all x, then y, then z
  std::vector<float> fpts_;  // pts_ - lo_ in float, if single precision
  bool use_simd_ = true, single_precision_ = false;
};

// Returns true when the hash grid is expected to be faster than the k-d tree
// at this scale. Like the exact/k-d choice it replaces, decide once per scale
// level: the k-d tree and the grid give the same sum up to summation order,
// but the decision samples points and costs O(32 n).
template <typename T>
bool UseHashGrid(const vnl_matrix<T>& moving, const vnl_matrix<T>& fixed,
                 T scale, double threshold = DEFAULT_GRID_PAIR_FRACTION) {
  return (fixed.cols() == 2 || fixed.cols() == 3) &&
         EstimatePairFractionWithinCutoff(moving, fixed, scale) > threshold;
}

}  // namespace gmmreg

#endif  // HASH_GRID_H_
