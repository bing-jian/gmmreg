#include "gmmreg/rigid_cost_function.h"

#include "gmmreg/utils/kdtree_gauss_transform.h"
#include "gmmreg/utils/rotation_utils.h"

namespace gmmreg {

double RigidCostFunction::Eval(const double& f, PointSet<double>* g) {
  // L2 version and KC version are equivalent in the rigid case.
  *g = -*g;
  return -f;
}

bool RigidCostFunction::GpuGaussTransform(double* energy) {
  if (!gpu_) return false;
  if (!gpu_terms_) gpu_terms_.reset(new CudaGaussTerms);
  const PointSet<double>& scene = base_->scene_;
  const PointSet<double>& moving = base_->transformed_model_;
  if (gpu_scene_stale_) {
    if (!gpu_terms_->SetScene(scene.data(), scene.rows(), scene.cols())) {
      return false;
    }
    gpu_scene_stale_ = false;
  }
  return gpu_terms_->Compute(moving.data(), moving.rows(), scale_,
                             scale_ * kDefaultEpsilonCoefficient, energy, gradient_.data(), nullptr,
                             nullptr);
}

double RigidCostFunction::f(const Vector<double>& x) {
  base_->PerformTransform(x);
  double gpu_energy = 0;
  if (GpuGaussTransform(&gpu_energy)) return Eval(gpu_energy, &gradient_);
  if (use_grid_ < 0) {
    use_grid_ = UseHashGrid(base_->transformed_model_, base_->scene_, scale_) &&
                grid_.Build(base_->scene_, scale_ * kDefaultEpsilonCoefficient);
  }
  double energy = use_grid_
                      ? grid_.CutoffGaussTransform(base_->transformed_model_, scale_, gradient_)
                      : FastGaussTransform(*(base_->scene_tree_.get()), base_->transformed_model_,
                                           scale_, gradient_);
  return Eval(energy, &gradient_);
}

void RigidCostFunction::gradf(const Vector<double>& x, Vector<double>& g) {
  /*     case 'rigid2d'
   *         [f, grad] = rigid_costfunc(transformed_model, scene, scale);
   *         grad = grad';
   *         g(1) = sum(grad(1,:));
   *         g(2) = sum(grad(2,:));
   *         grad = grad*model;
   *         theta = param(3);
   *         r = [-sin(theta) -cos(theta);
   *              cos(theta)  -sin(theta)];
   *         g(3) = sum(sum(grad.*r));
   *
   */
  const Vector<double> translation_gradient = gradient_.colwise().sum().transpose();
  const PointSet<double> gm = gradient_.transpose() * base_->model_;
  if (d_ == 2) {  // rigid2d
    const double theta = x[2];
    PointSet<double> r(2, 2);
    r << -sin(theta), -cos(theta), cos(theta), -sin(theta);
    g.head(2) = translation_gradient;
    g[2] = r.cwiseProduct(gm).sum();
  } else if (d_ == 3) {  // rigid3d
    /*
     *     case 'rigid3d'
     *        [f,grad] = rigid_costfunc(transformed_model, scene, scale);
     *         [r,gq] = quaternion2rotation(param(1:4));
     *         grad = grad';
     *         gm = grad*model;
     *         g(1) = sum(sum(gm.*gq{1}));
     *         g(2) = sum(sum(gm.*gq{2}));
     *         g(3) = sum(sum(gm.*gq{3}));
     *         g(4) = sum(sum(gm.*gq{4}));
     *         g(5) = sum(grad(1,:));
     *         g(6) = sum(grad(2,:));
     *         g(7) = sum(grad(3,:));
     */
    const Vector<double> q = x.head(4);
    PointSet<double> r(3, 3), g1(3, 3), g2(3, 3), g3(3, 3), g4(3, 3);
    Quaternion2Rotation<double>(q, r, g1, g2, g3, g4);
    g[0] = g1.cwiseProduct(gm).sum();
    g[1] = g2.cwiseProduct(gm).sum();
    g[2] = g3.cwiseProduct(gm).sum();
    g[3] = g4.cwiseProduct(gm).sum();
    g.tail(3) = translation_gradient;
  }
}

}  // namespace gmmreg
