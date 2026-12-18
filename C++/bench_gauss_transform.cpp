// Benchmark: exact vs kd-tree-truncated Gauss transform.
//
// Times one cost+gradient evaluation of GaussTransform (exact, O(mn)) and
// FastGaussTransform (kd-tree cutoff) at sigma = 0.5, 0.2, 0.1, 0.05 on
// normalized point sets, and reports the fraction of pairs within the cutoff.
// Also times a variant that reuses one neighbor buffer per thread.
//
// Usage:
//   bench_gauss_transform <model.txt> <scene.txt> <reps_exact>
// Example (dragon, downsampled):
//   bench_gauss_transform expts/dragon/prepared/pclouds/pcloud_00001.txt \
//                         expts/dragon/prepared/pclouds/pcloud_00002.txt 20
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include <omp.h>

#include "utils/gauss_transform.h"
#include "utils/fgt_utils.h"
#include "utils/normalization_utils.h"

using namespace gmmreg;
using Clock = std::chrono::steady_clock;

static vnl_matrix<double> LoadTxt(const std::string& path) {
  std::ifstream in(path);
  std::vector<double> v;
  std::string line;
  int rows = 0;
  while (std::getline(in, line)) {
    std::istringstream ss(line);
    double x, y, z;
    if (ss >> x >> y >> z) { v.push_back(x); v.push_back(y); v.push_back(z); ++rows; }
  }
  vnl_matrix<double> m(rows, 3);
  for (int i = 0; i < rows * 3; ++i) m.data_block()[i] = v[i];
  return m;
}

// Same as FastGaussTransform but reuses one neighbor buffer per thread
// instead of reserving n entries for every moving point.
template <typename T>
T FastGaussTransformReuse(const NanoflannTree<T>& tree, const vnl_matrix<T>& moving,
                          T scale, vnl_matrix<T>& gradient, long* n_pairs) {
  T* grad = gradient.data_block();
  int m = moving.rows(), dim = moving.cols();
  const T* A = moving.data_block();
  const T* B = tree.matrix_adaptor.derived().data_block();
  int n = tree.matrix_adaptor.derived().rows();
  T cutoff = scale * DEFAULT_EPSILON_COEFF, r2 = cutoff * cutoff;
  T inv_h2 = 1.0 / (scale * scale);
  nanoflann::SearchParams params;
  params.sorted = false;
  T cross = 0;
  long pairs = 0;
#pragma omp parallel reduction(+ : cross, pairs)
  {
    std::vector<std::pair<size_t, T>> nb;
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

template <typename F>
static double TimeMs(F f, int reps) {
  f();  // warm-up
  auto t0 = Clock::now();
  for (int r = 0; r < reps; ++r) f();
  return std::chrono::duration<double, std::milli>(Clock::now() - t0).count() / reps;
}

int main(int argc, char** argv) {
  if (argc < 4) { fprintf(stderr, "usage: %s model.txt scene.txt reps_exact\n", argv[0]); return 1; }
  vnl_matrix<double> model = LoadTxt(argv[1]), scene = LoadTxt(argv[2]);
  int reps_exact = atoi(argv[3]);
  vnl_vector<double> c; double s;
  Normalize(model, c, s);
  Normalize(scene, c, s);
  int m = model.rows(), n = scene.rows();
  printf("m=%d n=%d threads=%d\n", m, n, omp_get_max_threads());

  NanoflannTree<double> tree(scene);
  tree.tree.buildIndex();
  vnl_matrix<double> g(m, 3);

  printf("%6s %12s %12s %12s %10s %10s %10s\n", "sigma", "exact_ms", "kdtree_ms",
         "kdreuse_ms", "pairs_%", "e_exact", "e_kd");
  for (double sigma : {0.5, 0.2, 0.1, 0.05}) {
    double e_exact = 0, e_kd = 0;
    long pairs = 0;
    double t_exact = TimeMs([&] { e_exact = GaussTransform(model, scene, sigma, g); }, reps_exact);
    double t_kd = TimeMs([&] { e_kd = FastGaussTransform(tree, model, sigma, g); }, 5);
    double t_re = TimeMs([&] { FastGaussTransformReuse(tree, model, sigma, g, &pairs); }, 5);
    printf("%6.2f %12.2f %12.2f %12.2f %10.2f %10.3e %10.3e\n", sigma, t_exact, t_kd, t_re,
           100.0 * pairs / (double(m) * n), e_exact, e_kd);
  }
  return 0;
}
