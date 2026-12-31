// Benchmark: exact vs kd-tree-truncated Gauss transform.
//
// Times one cost+gradient evaluation of GaussTransform (exact, O(mn)) and
// FastGaussTransform (kd-tree cutoff) at sigma = 0.5, 0.2, 0.1, 0.05, 0.02 on
// normalized point sets, and reports the fraction of pairs within the cutoff.
// Also times a variant that reuses one neighbor buffer per thread, one that
// sums inside the k-d tree search callback (no neighbor list), and a
// uniform hash grid (cells of side = cutoff) in place of the k-d tree; the
// grid depends on sigma, so its time includes the per-sigma grid build.
//
// Usage:
//   bench_gauss_transform <model.txt> <scene.txt> <reps_exact>
// Example (dragon, downsampled):
//   bench_gauss_transform expts/dragon/prepared/pclouds/pcloud_00001.txt \
//                         expts/dragon/prepared/pclouds/pcloud_00002.txt 20
#include <omp.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "gmmreg/utils/gauss_transform.h"
#include "gmmreg/utils/kdtree_gauss_transform.h"
#include "gmmreg/utils/normalization_utils.h"

using gmmreg::FastGaussTransform;
using gmmreg::GaussTransform;
using gmmreg::kDefaultEpsilonCoefficient;
using gmmreg::KdTree;
using gmmreg::NanoflannTree;
using gmmreg::NeighborList;
using gmmreg::Normalize;
using Clock = std::chrono::steady_clock;

static gmmreg::PointSet<double> LoadTxt(const std::string& path) {
  std::ifstream in(path);
  std::vector<double> v;
  std::string line;
  int rows = 0;
  while (std::getline(in, line)) {
    std::istringstream ss(line);
    double x, y, z;
    if (ss >> x >> y >> z) {
      v.push_back(x);
      v.push_back(y);
      v.push_back(z);
      ++rows;
    }
  }
  gmmreg::PointSet<double> m(rows, 3);
  for (int i = 0; i < rows * 3; ++i) m.data()[i] = v[i];
  return m;
}

// Same as FastGaussTransform but reuses one neighbor buffer per thread
// instead of reserving n entries for every moving point.
template <typename T>
T FastGaussTransformReuse(const NanoflannTree<T>& tree, const gmmreg::PointSet<T>& moving, T scale,
                          gmmreg::PointSet<T>& gradient, long* n_pairs) {
  T* grad = gradient.data();
  int m = moving.rows(), dim = moving.cols();
  const T* A = moving.data();
  const T* B = tree.matrix_adaptor.derived().data();
  int n = tree.matrix_adaptor.derived().rows();
  T cutoff = scale * kDefaultEpsilonCoefficient, r2 = cutoff * cutoff;
  T inv_h2 = 1.0 / (scale * scale);
  nanoflann::SearchParameters params;
  params.sorted = false;
  T cross = 0;
  long pairs = 0;
#pragma omp parallel reduction(+ : cross, pairs)
  {
    NeighborList<T> nb;
#pragma omp for
    for (int j = 0; j < m; ++j) {
      nb.clear();
      size_t nf = tree.tree.radiusSearch(&A[j * dim], r2, nb, params);
      pairs += nf;
      for (int d = 0; d < dim; ++d) grad[j * dim + d] = 0;
      for (size_t i = 0; i < nf; ++i) {
        T c = std::exp(-nb[i].second * inv_h2);
        for (int d = 0; d < dim; ++d)
          grad[j * dim + d] -= c * 2.0 * (A[j * dim + d] - B[nb[i].first * dim + d]);
        cross += c;
      }
    }
  }
  T s = 1.0 / (scale * scale * m * n);
  for (int i = 0; i < m * dim; ++i) grad[i] *= s;
  *n_pairs = pairs;
  return cross / (m * n);
}

// nanoflann result set that accumulates the Gaussian terms as the k-d tree
// finds each neighbor, instead of collecting a neighbor list first. Isolates
// the tree traversal cost from the result-vector cost.
template <typename T, typename IndexT>
struct GaussAccumulator {
  using DistanceType = T;
  using IndexType = IndexT;
  T radius, inv_h2;
  const T* a;  // query point
  const T* B;  // tree points
  T g[3] = {0, 0, 0}, s = 0;
  size_t count = 0;
  size_t size() const { return count; }
  bool empty() const { return count == 0; }
  bool full() const { return true; }
  T worstDist() const { return radius; }
  void sort() {}
  bool addPoint(T dist2, IndexType i) {
    if (dist2 < radius) {
      const T c = std::exp(-dist2 * inv_h2);
      for (int d = 0; d < 3; ++d) g[d] -= c * 2.0 * (a[d] - B[i * 3 + d]);
      s += c;
      ++count;
    }
    return true;
  }
};

template <typename T>
T FusedKdGaussTransform(const NanoflannTree<T>& tree, const gmmreg::PointSet<T>& moving, T scale,
                        gmmreg::PointSet<T>& gradient, long* n_pairs) {
  const int m = moving.rows();
  const T* A = moving.data();
  const T* B = tree.matrix_adaptor.derived().data();
  const int n = tree.matrix_adaptor.derived().rows();
  T* grad = gradient.data();
  const T cutoff = scale * kDefaultEpsilonCoefficient;
  nanoflann::SearchParameters params;
  params.sorted = false;
  std::vector<T> row_sum(m, T(0));
  long pairs = 0;
#pragma omp parallel for reduction(+ : pairs)
  for (int j = 0; j < m; ++j) {
    GaussAccumulator<T, typename KdTree<T>::IndexType> acc{cutoff * cutoff, T(1) / (scale * scale),
                                                           &A[j * 3], B};
    pairs += tree.tree.radiusSearchCustomCallback(&A[j * 3], acc, params);
    for (int d = 0; d < 3; ++d) grad[j * 3 + d] = acc.g[d];
    row_sum[j] = acc.s;
  }
  T cross = 0;
  for (int j = 0; j < m; ++j) cross += row_sum[j];
  const T scl = 1.0 / (scale * scale * double(m) * n);
  for (int i = 0; i < m * 3; ++i) grad[i] *= scl;
  *n_pairs = pairs;
  return cross / (double(m) * n);
}

// Uniform grid with cell size >= the cutoff radius: every neighbor of a query
// lies in its own cell or one of the 26 adjacent cells. Points are counting-
// sorted by cell, so each cell's points are contiguous in memory. 3D only.
// The cell size depends on sigma, so the grid is rebuilt for every sigma
// (the k-d tree is built once); the timings below include that build.
template <typename T>
struct HashGrid3 {
  T h = 0, lo[3] = {0, 0, 0};
  int dims[3] = {0, 0, 0};
  std::vector<int> cell_start;  // size ncells + 1
  std::vector<T> pts;           // fixed points, sorted by cell, xyz interleaved

  // Builds the grid on `fixed` with cells of side >= `cell`. If the grid
  // would have more than 4n + 64 cells, cells are enlarged (still correct,
  // just more candidates per query).
  void Build(const gmmreg::PointSet<T>& fixed, T cell) {
    const int n = fixed.rows();
    const T* B = fixed.data();
    T hi[3];
    for (int d = 0; d < 3; ++d) lo[d] = hi[d] = n ? B[d] : 0;
    for (int i = 1; i < n; ++i)
      for (int d = 0; d < 3; ++d) {
        lo[d] = std::min(lo[d], B[i * 3 + d]);
        hi[d] = std::max(hi[d], B[i * 3 + d]);
      }
    h = cell;
    const long max_cells = 4L * n + 64;
    for (;;) {
      long total = 1;
      for (int d = 0; d < 3; ++d) {
        dims[d] = int((hi[d] - lo[d]) / h) + 1;
        total *= dims[d];
      }
      if (total <= max_cells) break;
      h *= T(1.25);
    }
    const int ncells = dims[0] * dims[1] * dims[2];
    std::vector<int> cell_of(n);
    cell_start.assign(ncells + 1, 0);
    for (int i = 0; i < n; ++i) {
      int c[3];
      for (int d = 0; d < 3; ++d) c[d] = std::min(dims[d] - 1, int((B[i * 3 + d] - lo[d]) / h));
      cell_of[i] = (c[2] * dims[1] + c[1]) * dims[0] + c[0];
      ++cell_start[cell_of[i] + 1];
    }
    for (int c = 0; c < ncells; ++c) cell_start[c + 1] += cell_start[c];
    std::vector<int> fill(cell_start.begin(), cell_start.end() - 1);
    pts.resize(3 * size_t(n));
    for (int i = 0; i < n; ++i) {
      const int k = fill[cell_of[i]]++;
      for (int d = 0; d < 3; ++d) pts[3 * size_t(k) + d] = B[i * 3 + d];
    }
  }
};

// Same sum as FastGaussTransform (pairs within the 3.03 sigma cutoff), using
// a HashGrid3 built for this sigma instead of the k-d tree.
template <typename T>
T HashGridGaussTransform(const HashGrid3<T>& grid, const gmmreg::PointSet<T>& moving, int n,
                         T scale, gmmreg::PointSet<T>& gradient, long* n_pairs) {
  const int m = moving.rows();
  const T* A = moving.data();
  T* grad = gradient.data();
  const T cutoff = scale * kDefaultEpsilonCoefficient, r2 = cutoff * cutoff;
  const T inv_h2 = 1.0 / (scale * scale);
  std::vector<T> row_sum(m, T(0));
  long pairs = 0;
#pragma omp parallel for reduction(+ : pairs)
  for (int j = 0; j < m; ++j) {
    const T* a = &A[j * 3];
    int lo_c[3], hi_c[3];
    bool empty = false;
    for (int d = 0; d < 3; ++d) {
      // Cells overlapping [a - cutoff, a + cutoff] along axis d.
      const T u = (a[d] - grid.lo[d]) / grid.h;
      const T w = cutoff / grid.h;
      lo_c[d] = std::max(0, int(std::floor(u - w)));
      hi_c[d] = std::min(grid.dims[d] - 1, int(std::floor(u + w)));
      if (lo_c[d] > hi_c[d]) empty = true;
    }
    T g[3] = {0, 0, 0}, s = 0;
    if (!empty) {
      for (int cz = lo_c[2]; cz <= hi_c[2]; ++cz)
        for (int cy = lo_c[1]; cy <= hi_c[1]; ++cy) {
          // Cells cx = lo..hi in one row are adjacent in the sorted array.
          const int row = (cz * grid.dims[1] + cy) * grid.dims[0];
          const int b = grid.cell_start[row + lo_c[0]];
          const int e = grid.cell_start[row + hi_c[0] + 1];
          for (int k = b; k < e; ++k) {
            const T* p = &grid.pts[3 * size_t(k)];
            const T dx = a[0] - p[0], dy = a[1] - p[1], dz = a[2] - p[2];
            const T dist2 = dx * dx + dy * dy + dz * dz;
            if (dist2 > r2) continue;
            const T c = std::exp(-dist2 * inv_h2);
            g[0] -= c * 2.0 * dx;
            g[1] -= c * 2.0 * dy;
            g[2] -= c * 2.0 * dz;
            s += c;
            ++pairs;
          }
        }
    }
    for (int d = 0; d < 3; ++d) grad[j * 3 + d] = g[d];
    row_sum[j] = s;
  }
  T cross = 0;
  for (int j = 0; j < m; ++j) cross += row_sum[j];
  const T scl = 1.0 / (scale * scale * double(m) * n);
  for (int i = 0; i < m * 3; ++i) grad[i] *= scl;
  *n_pairs = pairs;
  return cross / (double(m) * n);
}

template <typename F>
static double TimeMs(F f, int reps) {
  f();  // warm-up
  auto t0 = Clock::now();
  for (int r = 0; r < reps; ++r) f();
  return std::chrono::duration<double, std::milli>(Clock::now() - t0).count() / reps;
}

int main(int argc, char** argv) {
  if (argc < 4) {
    fprintf(stderr, "usage: %s model.txt scene.txt reps_exact\n", argv[0]);
    return 1;
  }
  gmmreg::PointSet<double> model = LoadTxt(argv[1]), scene = LoadTxt(argv[2]);
  int reps_exact = atoi(argv[3]);
  gmmreg::Vector<double> c;
  double s;
  Normalize(model, c, s);
  Normalize(scene, c, s);
  int m = model.rows(), n = scene.rows();
  printf("m=%d n=%d threads=%d\n", m, n, omp_get_max_threads());

  NanoflannTree<double> tree(scene);
  double t_tree = TimeMs([&] { tree.tree.buildIndex(); }, 5);
  gmmreg::PointSet<double> g(m, 3);
  printf("k-d tree build: %.2f ms (once for all sigmas)\n", t_tree);

  printf("%6s %10s %10s %10s %10s %10s %10s %8s %10s %10s %10s\n", "sigma", "exact_ms", "kdtree_ms",
         "kdreuse_ms", "kdfused_ms", "grid_ms", "gbuild_ms", "pairs_%", "e_exact", "e_kd",
         "e_grid");
  for (double sigma : {0.5, 0.2, 0.1, 0.05, 0.02}) {
    double e_exact = 0, e_kd = 0, e_grid = 0;
    long pairs = 0, grid_pairs = 0;
    double t_exact = TimeMs([&] { e_exact = GaussTransform(model, scene, sigma, g); }, reps_exact);
    double t_kd = TimeMs([&] { e_kd = FastGaussTransform(tree, model, sigma, g); }, 5);
    double t_re = TimeMs([&] { FastGaussTransformReuse(tree, model, sigma, g, &pairs); }, 5);
    gmmreg::PointSet<double> g_kd = g;  // FastGaussTransformReuse's gradient
    long fused_pairs = 0;
    double t_fu = TimeMs([&] { FusedKdGaussTransform(tree, model, sigma, g, &fused_pairs); }, 5);
    const double fused_diff = (g - g_kd).cwiseAbs().maxCoeff() / g_kd.cwiseAbs().maxCoeff();
    HashGrid3<double> grid;
    const double cutoff = sigma * kDefaultEpsilonCoefficient;
    double t_gb = TimeMs([&] { grid.Build(scene, cutoff); }, 5);
    double t_grid = TimeMs(
        [&] {
          HashGrid3<double> gr;
          gr.Build(scene, cutoff);
          e_grid = HashGridGaussTransform(gr, model, n, sigma, g, &grid_pairs);
        },
        5);
    const double grad_diff = (g - g_kd).cwiseAbs().maxCoeff() / g_kd.cwiseAbs().maxCoeff();
    printf("%6.2f %10.2f %10.2f %10.2f %10.2f %10.2f %10.2f %8.2f %10.3e %10.3e %10.3e%s\n", sigma,
           t_exact, t_kd, t_re, t_fu, t_grid, t_gb, 100.0 * pairs / (double(m) * n), e_exact, e_kd,
           e_grid, (grid_pairs == pairs && fused_pairs == pairs) ? "" : "  PAIR COUNT MISMATCH");
    if (fused_diff > 1e-9) printf("       fused gradient differs: %.2e relative\n", fused_diff);
    if (grad_diff > 1e-9) printf("       grid gradient differs: %.2e relative\n", grad_diff);
  }
  return 0;
}
