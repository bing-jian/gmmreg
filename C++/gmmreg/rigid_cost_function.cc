#include "gmmreg/rigid_cost_function.h"

#ifdef USE_KDTREE
#include "gmmreg/utils/kdtree_gauss_transform.h"
#else
#include "gmmreg/utils/gauss_transform.h"
#endif

#include "gmmreg/utils/rotation_utils.h"

namespace gmmreg {

double RigidCostFunction::Eval(const double& f, vnl_matrix<double>* g) {
  // L2 version and KC version are equivalent in the rigid case.
  *g = -*g;
  return -f;
}

bool RigidCostFunction::GpuGaussTransform(double* energy) {
  if (!gpu_) return false;
  if (!gpu_terms_) gpu_terms_.reset(new CudaGaussTerms);
  const vnl_matrix<double>& scene = base_->scene_;
  const vnl_matrix<double>& moving = base_->transformed_model_;
  if (gpu_scene_stale_) {
    if (!gpu_terms_->SetScene(scene.data_block(), scene.rows(), scene.cols())) {
      return false;
    }
    gpu_scene_stale_ = false;
  }
  return gpu_terms_->Compute(moving.data_block(), moving.rows(), scale_,
                             scale_ * DEFAULT_EPSILON_COEFF, energy,
                             gradient_.data_block(), nullptr, nullptr);
}

double RigidCostFunction::f(const vnl_vector<double>& x) {
  base_->PerformTransform(x);
  double gpu_energy = 0;
  if (GpuGaussTransform(&gpu_energy)) return Eval(gpu_energy, &gradient_);
#ifdef USE_KDTREE
  if (use_grid_ < 0) {
    use_grid_ = UseHashGrid(base_->transformed_model_, base_->scene_, scale_) &&
                grid_.Build(base_->scene_, scale_ * DEFAULT_EPSILON_COEFF);
  }
  double energy =
      use_grid_
          ? grid_.CutoffGaussTransform(base_->transformed_model_, scale_,
                                       gradient_)
          : FastGaussTransform(*(base_->scene_tree_.get()),
                               base_->transformed_model_, scale_, gradient_);
#else
  double energy = GaussTransform(base_->transformed_model_, base_->scene_,
                                 scale_, gradient_);
#endif
  return Eval(energy, &gradient_);
}

void RigidCostFunction::gradf(const vnl_vector<double>& x, vnl_vector<double>& g) {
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
  int i = 0;
  vnl_matrix<double> r;
  vnl_matrix<double> gm;
  if (d_ == 2) {  // rigid2d
    g[0] = gradient_.get_column(0).sum();
    g[1] = gradient_.get_column(1).sum();
    r.set_size(2, 2);
    double theta = x[2];
    r[0][0] = -sin(theta);
    r[0][1] = -cos(theta);
    r[1][0] = cos(theta);
    r[1][1] = -sin(theta);
    gm = gradient_.transpose() * base_->model_;
    g[2] = 0;
    for (i = 0; i < 2; ++i) {
      for (int j = 0; j < 2; ++j) {
        g[2] += r[i][j] * gm[i][j];
      }
    }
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
    g[4] = gradient_.get_column(0).sum();
    g[5] = gradient_.get_column(1).sum();
    g[6] = gradient_.get_column(2).sum();

    vnl_vector<double> q;
    q.set_size(4);
    for (i = 0; i < 4; ++i) {
      q[i] = x[i];
    }
    r.set_size(3, 3);
    vnl_matrix<double> g1, g2, g3, g4;
    g1.set_size(3, 3);
    g2.set_size(3, 3);
    g3.set_size(3, 3);
    g4.set_size(3, 3);
    Quaternion2Rotation<double>(q, r, g1, g2, g3, g4);
    gm = gradient_.transpose() * base_->model_;
    g[0] = 0;
    for (i = 0; i < 3; ++i) {
      for (int j = 0; j < 3; ++j) {
        g[0] += g1[i][j] * gm[i][j];
      }
    }
    g[1] = 0;
    for (i = 0; i < 3; ++i) {
      for (int j = 0; j < 3; ++j) {
        g[1] += g2[i][j] * gm[i][j];
      }
    }
    g[2] = 0;
    for (i = 0; i < 3; ++i) {
      for (int j = 0; j < 3; ++j) {
        g[2] += g3[i][j] * gm[i][j];
      }
    }
    g[3] = 0;
    for (i = 0; i < 3; ++i) {
      for (int j = 0; j < 3; ++j) {
        g[3] += g4[i][j] * gm[i][j];
      }
    }
  }
}

}  // namespace gmmreg
