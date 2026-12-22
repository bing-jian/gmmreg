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

#include <memory>

#include <vnl/vnl_matrix.h>

#include "fgt_utils.h"
#include "hash_grid.h"

namespace gmmreg {

template <typename T>
class GaussTerms {
 public:
  /// `grid_pair_fraction` is UseHashGrid's threshold: 0 always uses the grid
  /// (when there are pairs within the cutoff), and a value above 1 never does.
  explicit GaussTerms(double grid_pair_fraction = DEFAULT_GRID_PAIR_FRACTION)
      : grid_pair_fraction_(grid_pair_fraction) {}

  /// Call when the scale changes: the grid or k-d tree choice is made again,
  /// and the scene grid rebuilt, at the next Compute.
  void Reset() { use_scene_grid_ = use_self_grid_ = -1; }

  /// Whether the grids may use HashGrid's single-precision kernel. Call
  /// before Reset: the scene grid takes it when rebuilt.
  void set_single_precision(bool single) {
    scene_grid_.set_single_precision(single);
    self_grid_.set_single_precision(single);
  }

  /// self = cutoff Gauss transform of `moving` against itself, cross = of
  /// `moving` against the scene `scene_tree` was built on, each with its
  /// gradient with respect to `moving` (m x dim), scaled as
  /// FastGaussTransform's.
  void Compute(const vnl_matrix<T>& moving, const NanoflannTree<T>& scene_tree,
               T scale, T* self, vnl_matrix<T>& self_gradient, T* cross,
               vnl_matrix<T>& cross_gradient) {
    const vnl_matrix<T>& scene = scene_tree.matrix_adaptor.derived();
    const T cutoff = scale * DEFAULT_EPSILON_COEFF;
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
  double grid_pair_fraction_;
  int use_scene_grid_ = -1, use_self_grid_ = -1;  // -1: not yet decided
  HashGrid<T> scene_grid_, self_grid_;
  std::unique_ptr<NanoflannTree<T>> self_tree_;
};

}  // namespace gmmreg

#endif  // GMMREG_UTILS_GAUSS_TERMS_H_
