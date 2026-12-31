#include "gmmreg/tps_cost_function.h"

#include "gmmreg/utils/kdtree_gauss_transform.h"

namespace gmmreg {

double TpsL2CostFunction::Eval(const double f1, const double f2, const PointSet<double>& g1,
                               const PointSet<double>& g2) {
  /* L2 version */
  double f = f1 - 2 * f2;
  gradient_ = 2 * g1 - 2 * g2;
  return f;
}

double TpsKcCostFunction::Eval(const double f1, const double f2, const PointSet<double>& g1,
                               const PointSet<double>& g2) {
  /* -KC^2 version */
  double f21 = f2 / f1;
  double f = -f2 * f21;
  gradient_ = (2 * f21 * f21) * g1 - (2 * f21) * g2;
  return f;
}

double TpsCostFunction::f(const Vector<double>& x) {
  base_->PerformTransform(x);

  double energy1, energy2;
  gauss_terms_.Compute(base_->transformed_model_, *base_->scene_tree_, scale_, &energy1, gradient1_,
                       &energy2, gradient2_);

  double bending = base_->BendingEnergy();
  double energy = Eval(energy1, energy2, gradient1_, gradient2_);
  energy += lambda_ * bending;
  return energy;
}

void TpsCostFunction::gradf(const Vector<double>& x, Vector<double>& g) {
  base_->ComputeGradient(lambda_, gradient_, grad_all_);
  // With the affine part fixed, g holds only the rows after it.
  const int start_row = fix_affine_ ? d_ + 1 : 0;
  AsPointSet(g, d_) = grad_all_.bottomRows(n_ - start_row);
}

void TpsCostFunction::PrepareParamGradient() {
  gradient_.resize(m_, d_);
  grad_all_.resize(n_, d_);
}

}  // namespace gmmreg
