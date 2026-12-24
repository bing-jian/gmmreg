#ifndef GMMREG_UTILS_GAUSS_TERMS_H_
#define GMMREG_UTILS_GAUSS_TERMS_H_

// The two cutoff Gauss transforms in the TPS and GRBF costs: the moving
// (transformed model) points against themselves, and against the scene.
//
// Each is computed on a hash grid or a k-d tree, chosen once per scale by
// UseHashGrid, as rigid registration does for its one term. The scene grid
// is built once per scale; the moving points change at every evaluation, so
// their grid (a counting sort, O(m)) or k-d tree is rebuilt each time. Both
// structures give the same sums up to the order of addition, and both add
// per-row sums in index order, so results do not depend on the number of
// OpenMP threads.
//
// With set_gpu(true), and a build and machine that have the CUDA path
// (cuda/gauss_transform_cuda.h), both terms are summed on the GPU instead,
// in single precision; if that fails, Compute falls back to the CPU.

#include <memory>
#include <type_traits>

#include <vnl/vnl_matrix.h>

#include "gmmreg/cuda/gauss_transform_cuda.h"
#include "gmmreg/utils/kdtree_gauss_transform.h"
#include "gmmreg/utils/hash_grid.h"

namespace gmmreg {

template <typename T>
class GaussTerms {
 public:
  /// `grid_pair_fraction` is UseHashGrid's threshold: 0 always uses the grid
  /// (when there are pairs within the cutoff), and a value above 1 never does.
  explicit GaussTerms(double grid_pair_fraction = kDefaultGridPairFraction)
      : grid_pair_fraction_(grid_pair_fraction) {}

  /// Call when the scale changes: the grid or k-d tree choice is made again,
  /// and the scene grid rebuilt, at the next Compute.
  /// The GPU's copy of the scene is uploaded again too.
  void Reset() {
    use_scene_grid_ = use_self_grid_ = -1;
    gpu_scene_stale_ = true;
  }

  /// Whether the grids may use HashGrid's single-precision kernel. Call
  /// before Reset: the scene grid takes it when rebuilt.
  void set_single_precision(bool single) {
    scene_grid_.set_single_precision(single);
    self_grid_.set_single_precision(single);
  }

  /// Whether to sum on the GPU when possible (only for T = double). Takes
  /// effect at the next Compute.
  void set_gpu(bool gpu) { gpu_ = gpu && std::is_same<T, double>::value; }

  /// Whether the last Compute ran on the GPU.
  bool last_on_gpu() const { return last_on_gpu_; }

  /// self = cutoff Gauss transform of `moving` against itself, cross = of
  /// `moving` against the scene `scene_tree` was built on, each with its
  /// gradient with respect to `moving` (m x dim), scaled as
  /// FastGaussTransform's.
  void Compute(const vnl_matrix<T>& moving, const NanoflannTree<T>& scene_tree,
               T scale, T* self, vnl_matrix<T>& self_gradient, T* cross,
               vnl_matrix<T>& cross_gradient) {
    const vnl_matrix<T>& scene = scene_tree.matrix_adaptor.derived();
    const T cutoff = scale * kDefaultEpsilonCoefficient;
    last_on_gpu_ = gpu_ && ComputeOnGpu(moving, scene, scale, cutoff, self,
                                        self_gradient, cross, cross_gradient);
    if (last_on_gpu_) return;
    if (use_scene_grid_ < 0) {
      use_scene_grid_ =
          UseHashGrid(moving, scene, scale, grid_pair_fraction_) &&
          scene_grid_.Build(scene, cutoff);
    }
    if (use_self_grid_ < 0) {
      use_self_grid_ = UseHashGrid(moving, moving, scale, grid_pair_fraction_);
    }

    // A grid on the moving points fails to build only if a coordinate is not
    // finite; the k-d tree then gives the same result as before this class.
    if (use_self_grid_ && self_grid_.Build(moving, cutoff)) {
      *self = self_grid_.CutoffGaussTransform(moving, scale, self_gradient);
    } else {
      self_tree_.reset(new NanoflannTree<T>(moving));
      self_tree_->tree.buildIndex();
      *self = FastGaussTransform(*self_tree_, moving, scale, self_gradient);
    }
    *cross = use_scene_grid_
                 ? scene_grid_.CutoffGaussTransform(moving, scale, cross_gradient)
                 : FastGaussTransform(scene_tree, moving, scale, cross_gradient);
  }

 private:
  bool ComputeOnGpu(const vnl_matrix<T>& moving, const vnl_matrix<T>& scene,
                    T scale, T cutoff, T* self, vnl_matrix<T>& self_gradient,
                    T* cross, vnl_matrix<T>& cross_gradient) {
    if constexpr (std::is_same<T, double>::value) {
      if (!gpu_terms_) gpu_terms_.reset(new CudaGaussTerms);
      const int n = scene.rows(), dim = scene.cols();
      if (gpu_scene_stale_ || !gpu_terms_->HasScene(scene.data_block(), n, dim)) {
        if (!gpu_terms_->SetScene(scene.data_block(), n, dim)) return false;
        gpu_scene_stale_ = false;
      }
      return gpu_terms_->Compute(moving.data_block(), moving.rows(), scale,
                                 cutoff, cross, cross_gradient.data_block(),
                                 self, self_gradient.data_block());
    } else {
      return false;
    }
  }

  double grid_pair_fraction_;
  bool gpu_ = false, last_on_gpu_ = false, gpu_scene_stale_ = true;
  std::unique_ptr<CudaGaussTerms> gpu_terms_;
  int use_scene_grid_ = -1, use_self_grid_ = -1;  // -1: not yet decided
  HashGrid<T> scene_grid_, self_grid_;
  std::unique_ptr<NanoflannTree<T>> self_tree_;
};

}  // namespace gmmreg

#endif  // GMMREG_UTILS_GAUSS_TERMS_H_
