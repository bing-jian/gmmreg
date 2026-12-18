#ifndef FGT_UTILS_H_
#define FGT_UTILS_H_

// Code for computing the direct Gauss transform using a kd-tree.

#include <vnl/vnl_matrix.h>
#include <vnl/vnl_vector.h>

#include <algorithm>

#include "gauss_transform.h"
// Trees are built single-threaded (queries run under OpenMP), so nanoflann's
// std::async build path is not needed.
#ifndef NANOFLANN_NO_THREADS
#define NANOFLANN_NO_THREADS
#endif
#include "nanoflann.hpp"

using namespace nanoflann;

namespace gmmreg {

/// The default fgt epsilon.
const double DEFAULT_EPSILON = 1e-4;
const double DEFAULT_EPSILON_COEFF = 3.034854258770293;
// std::sqrt(std::log(1.0 / DEFAULT_EPSILON))

/// Above this fraction of (moving, fixed) pairs within the cutoff radius, the
/// kd-tree search costs more than it saves and the exact O(mn) sum is faster.
/// bench_gauss_transform on the dragon scans measured the crossover at ~0.45
/// (the kd-tree costs ~2.2x more per visited pair than the exact loop).
const double DEFAULT_EXACT_PAIR_FRACTION = 0.4;

template <typename T>
using PointCloud = vnl_matrix<T>;

// This is the "dataset to kd-tree" adaptor class:
template <typename Derived>
struct PointCloudAdaptor {
  typedef typename Derived::element_type coord_t;

  const Derived& obj;  //!< A const ref to the data set origin

  /// The constructor that sets the data set source
  PointCloudAdaptor(const Derived& obj_) : obj(obj_) {}

  /// CRTP helper method
  inline const Derived& derived() const { return obj; }

  // Must return the number of data points
  inline size_t kdtree_get_point_count() const {
    // return derived().pts.size();
    return derived().rows();
  }

  // Returns the dim'th component of the idx'th point in the class:
  // Since this is inlined and the "dim" argument is typically an immediate
  // value, the
  //  "if/else's" are actually solved at compile time.
  inline coord_t kdtree_get_pt(const size_t idx, const size_t dim) const {
    return derived()(idx, dim);
  }

  // Optional bounding-box computation: return false to default to a standard
  // bbox computation loop.
  //   Return true if the BBOX was already computed by the class and returned in
  //   "bb" so it can be avoided to redo it again.
  //   Look at bb.size() to find out the expected dimensionality (e.g. 2 or 3
  //   for point clouds)
  template <class BBOX>
  bool kdtree_get_bbox(BBOX& /*bb*/) const {
    return false;
  }

};  // end of PointCloudAdaptor

template <typename T>
using MatrixAdaptor = PointCloudAdaptor<PointCloud<T>>;

template <typename T>
using MyKdTree =
    KDTreeSingleIndexAdaptor<L2_Simple_Adaptor<T, MatrixAdaptor<T>>,
                             MatrixAdaptor<T>>;

/// Result list of MyKdTree<T>::radiusSearch: (index, squared distance) pairs.
template <typename T>
using NeighborList =
    std::vector<nanoflann::ResultItem<typename MyKdTree<T>::IndexType, T>>;

template <typename T>
struct NanoflannTree {
  NanoflannTree(const PointCloud<T>& source)
      : matrix_adaptor({source}),
        // Callers build the index with tree.buildIndex(), as nanoflann 1.3
        // required; skip the constructor's build so it is not done twice.
        tree(int(source.cols()), matrix_adaptor,
             KDTreeSingleIndexAdaptorParams(
                 10 /* max leaf */,
                 KDTreeSingleIndexAdaptorFlags::SkipInitialBuildIndex)) {}

  NanoflannTree(const NanoflannTree&) = delete;
  NanoflannTree& operator=(const NanoflannTree&) = delete;
  NanoflannTree& operator=(NanoflannTree&&) = delete;

  MatrixAdaptor<T> matrix_adaptor;
  MyKdTree<T> tree;
};

template <typename T>
T FastGaussTransform(const NanoflannTree<T>& tree, const PointCloud<T>& moving,
                     T scale, vnl_matrix<T>& gradient) {
  T* grad = gradient.data_block();

  int m = moving.rows();
  int dim = moving.cols();

  T cross_term = 0;
  #pragma omp parallel for
  for (int i = 0; i < m * dim; ++i) {
    grad[i] = 0;
  }
  const T* A = moving.data_block();
  const T* B = tree.matrix_adaptor.derived().data_block();
  int n = tree.matrix_adaptor.derived().rows();

  T cutoff_radius = scale * DEFAULT_EPSILON_COEFF;
  T r2 = cutoff_radius * cutoff_radius;

  T h2 = scale * scale;
  T inv_h2 = 1.0 / h2;

  nanoflann::SearchParameters params;
  params.sorted = false;

  // Per-row sums added in index order: deterministic for any thread count
  // (an OpenMP reduction adds per-thread partials in arbitrary order).
  std::vector<T> row_sum(m, T(0));
  #pragma omp parallel for
  for (int j = 0; j < m; ++j) {
    NeighborList<T> indices_distances;
    indices_distances.reserve(unsigned(n));

    size_t nfound =
        tree.tree.radiusSearch(&A[j * dim], r2, indices_distances, params);
    T cost_ij = 0;
    for (size_t i = 0; i < nfound; ++i) {
      const auto entry = indices_distances[i];
      cost_ij = std::exp(-entry.second * inv_h2);
      for (int d = 0; d < dim; ++d) {
        grad[j * dim + d] -=
            cost_ij * 2.0 * (A[j * dim + d] - B[entry.first * dim + d]);
      }
      row_sum[j] += cost_ij;
    }
  }
  for (int j = 0; j < m; ++j) cross_term += row_sum[j];
  h2 *= m * n;
  inv_h2 = 1.0 / h2;

  #pragma omp parallel for
  for (int i = 0; i < m * dim; ++i) {
    grad[i] *= inv_h2;
  }
  return cross_term / (m * n);
}

// Estimates the fraction of (moving, fixed) pairs whose distance is within the
// FastGaussTransform cutoff radius, by brute-force counting for up to
// `max_samples` evenly spaced moving points. Costs O(max_samples * n).
template <typename T>
double EstimatePairFractionWithinCutoff(const vnl_matrix<T>& moving,
                                        const vnl_matrix<T>& fixed, T scale,
                                        int max_samples = 32) {
  const int m = moving.rows(), n = fixed.rows(), dim = moving.cols();
  if (m == 0 || n == 0) return 0.0;
  const int samples = std::min(m, max_samples);
  const T cutoff = scale * DEFAULT_EPSILON_COEFF;
  const T r2 = cutoff * cutoff;
  const T* A = moving.data_block();
  const T* B = fixed.data_block();
  long count = 0;
  for (int k = 0; k < samples; ++k) {
    const int i = int((long(k) * m) / samples);
    for (int j = 0; j < n; ++j) {
      T dist2 = 0;
      for (int d = 0; d < dim; ++d) {
        const T diff = A[i * dim + d] - B[j * dim + d];
        dist2 += diff * diff;
      }
      if (dist2 <= r2) ++count;
    }
  }
  return double(count) / (double(samples) * n);
}

// Returns true when the exact GaussTransform is expected to be faster than
// the kd-tree FastGaussTransform at this scale. Callers should decide once
// per scale level, not per evaluation: the two sums differ by up to
// DEFAULT_EPSILON, and switching mid-optimization would make the cost jump.
template <typename T>
bool UseExactGaussTransform(const vnl_matrix<T>& moving,
                            const vnl_matrix<T>& fixed, T scale,
                            double threshold = DEFAULT_EXACT_PAIR_FRACTION) {
  return EstimatePairFractionWithinCutoff(moving, fixed, scale) > threshold;
}

// Finds all pairs (j, i) of points of `moving` within the k-d tree cutoff,
// for FastSelfGaussTransform. The tree must have been built on `moving`
// itself (same matrix object): its indices refer to the tree's points, so a
// tree on another set would yield pairs that are out of range or wrong.
// Returns false, with `edges` empty, if the tree was built on other points.
template <typename T>
[[nodiscard]] bool FastNeighborSearch(const NanoflannTree<T>& tree,
                                      const vnl_matrix<T>& moving, T scale,
                                      std::vector<std::pair<int, int>>* edges) {
  edges->clear();
  if (&tree.matrix_adaptor.derived() != &moving) {
    return false;
  }
  int m = moving.rows();
  edges->reserve(10 * m);
  int dim = moving.cols();

  const T* A = moving.data_block();
  const T* B = tree.matrix_adaptor.derived().data_block();
  int n = tree.matrix_adaptor.derived().rows();

  T cutoff_radius = scale * DEFAULT_EPSILON_COEFF;
  T r2 = cutoff_radius * cutoff_radius;

  nanoflann::SearchParameters params;
  params.sorted = false;

  #pragma omp for
  for (int j = 0; j < m; ++j) {
    NeighborList<T> indices_distances;
    indices_distances.reserve(unsigned(n));

    size_t nfound =
        tree.tree.radiusSearch(&A[j * dim], r2, indices_distances, params);
    for (size_t i = 0; i < nfound; ++i) {
      edges->emplace_back(j, int(indices_distances[i].first));
    }
  }
  return true;
}

template <typename T>
T FastSelfGaussTransform(const vnl_matrix<T>& pts,
                         const std::vector<std::pair<int, int>>& edges, T scale,
                         vnl_matrix<T>& gradient) {
  T* grad = gradient.data_block();

  int m = pts.rows();
  int dim = pts.cols();

  int total_dim = m * dim;
  T cross_term = 0;
  for (int i = 0; i < total_dim; ++i) {
    grad[i] = 0;
  }

  T h2 = scale * scale;
  T inv_h2 = 1.0 / h2;

  const T* A = pts.data_block();

  int total_edges = edges.size();
  // No omp parallel here: grad[i] and grad[j] are written by multiple edges
  // sharing the same endpoint, causing a data race under parallel execution.
  for (int k = 0; k < total_edges; ++k) {
    int i = edges[k].first;
    int j = edges[k].second;
    T dist_ij = 0;
    for (int d = 0; d < dim; ++d) {
      dist_ij +=
          (A[i * dim + d] - A[j * dim + d]) * (A[i * dim + d] - A[j * dim + d]);
    }
    T cost_ij = std::exp(-dist_ij * inv_h2);
    for (int d = 0; d < dim; ++d) {
      grad[i * dim + d] -= cost_ij * 2.0 * (A[i * dim + d] - A[j * dim + d]);
      grad[j * dim + d] -= cost_ij * 2.0 * (A[j * dim + d] - A[i * dim + d]);
    }
    cross_term += cost_ij;
  }
  h2 *= m * m;
  inv_h2 = 1.0 / h2;
  #pragma omp parallel for
  for (int i = 0; i < m * dim; ++i) {
    grad[i] *= inv_h2;
  }
  return cross_term / (m * m);
}

}  // namespace gmmreg

#endif  // FGT_UTILS_H_
