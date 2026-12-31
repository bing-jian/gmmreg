#include "gmmreg/tps_registration.h"

#include <vnl/algo/vnl_lbfgs.h>
#include <vnl/vnl_matrix.h>

#include <fstream>
#include <iostream>

#include "gmmreg/utils/io_utils.h"
#include "gmmreg/utils/misc_utils.h"
#include "gmmreg/utils/rbf_utils.h"
#include "gmmreg/utils/vnl_eigen.h"

namespace gmmreg {

int TpsRegistration::PrepareInput(const std::string& config_file) {
  if (RegistrationBase::PrepareInput(config_file) < 0) return -1;
  const std::string ctrl_pts_file =
      gmmreg::GetConfigString(common_section_, "ctrl_pts", "", config_file);
  if (SetCtrlPts(ctrl_pts_file.c_str()) < 0) {
    // TODO: compute the ctrl pts on the fly
    return -1;
  }
  return 0;
}

void TpsRegistration::StartRegistration(vnl_vector<double>& params) {
  vnl_lbfgs minimizer(*func_);
  func_->SetBase(this);
  for (unsigned int k = 0; k < level_; ++k) {
    // If enabled, single precision or the GPU (also single precision) at the
    // coarse levels, which cost the most (the cutoff ball covers much of the
    // shape); the last level refines in double on the CPU.
    func_->SetSinglePrecision(single_precision_ != 0 && k + 1 < level_);
    func_->SetGpu(gpu_ != 0 && k + 1 < level_);
    func_->SetScale(scales_[k]);
    func_->SetLambda(lambdas_[k]);
    bool fix_affine = (fix_affine_levels_[k] == 1);
    func_->SetFixAffine(fix_affine);
    func_->PrepareParamGradient();
    SetParam(params);
    int n_max_func_evals = max_func_evals_[k];
    minimizer.set_max_function_evals(n_max_func_evals);
    // For more options, please see
    // https://public.kitware.com/vxl/doc/release/core/vnl/html/vnl__nonlinear__minimizer_8h_source.html
    // vnl_lbfgs sets no code when it converges, so the code stays at its
    // initial value, ERROR_FAILURE: only the return value tells the two apart.
    const bool converged = minimizer.minimize(params);
    if (!converged && minimizer.get_failure_code() < 0) {
      break;
    }
    double fxval = func_->f(params);
    std::cout << "Cost function minimized to " << fxval << std::endl
              << "# of iterations: " << minimizer.get_num_iterations() << ", "
              << "# of evaluations: " << minimizer.get_num_evaluations() << std::endl;
  }
}

void TpsRegistration::ApplyInitParams(const RegistrationInput& input) {
  if (input.init_affine.rows() > 0 && input.init_tps.rows() > 0) {
    SetInitParams(input.init_affine, input.init_tps);  // public matrix overload
  } else {
    SetInitParams("");  // file-based path with empty name → identity affine + zero tps
  }
}

int TpsRegistration::SetInitParams(const vnl_matrix<double>& affine,
                                   const vnl_matrix<double>& tps) {
  if (affine.rows() != d_ + 1 || affine.cols() != d_ || tps.rows() != n_ - d_ - 1 ||
      tps.cols() != d_) {
    std::cerr << "The initial affine and TPS parameters must be " << d_ + 1 << " x " << d_
              << " and " << n_ - d_ - 1 << " x " << d_ << "." << std::endl;
    return -1;
  }
  params_.resize(n_, d_);
  Affine() = AsEigen(affine);
  Tps() = AsEigen(tps);
  return 0;
}

int TpsRegistration::SetInitParams(const std::string& config_file) {
  if (n_ <= d_ + 1) {
    std::cerr << "TPS registration needs more than " << d_ + 1 << " control points." << std::endl;
    return -1;
  }
  // The defaults: the identity transform.
  vnl_matrix<double> affine(d_ + 1, d_, 0.0), tps(n_ - d_ - 1, d_, 0.0);
  AsEigen(affine).bottomRows(d_).setIdentity();
  const std::string init_affine_file =
      gmmreg::GetConfigString(common_section_, "init_affine", "", config_file);
  if (!init_affine_file.empty() && LoadMatrixFromTxt(init_affine_file.c_str(), affine) < 0) {
    return -1;
  }
  const std::string init_tps_file =
      gmmreg::GetConfigString(common_section_, "init_tps", "", config_file);
  if (!init_tps_file.empty() && LoadMatrixFromTxt(init_tps_file.c_str(), tps) < 0) {
    return -1;
  }
  return SetInitParams(affine, tps);
}

void TpsRegistration::PrepareBasisKernel() {
  // TODO(bing-jian): detect singularity of the data
  ComputeTPSKernel(AsEigen(model_), AsEigen(ctrl_pts_), U_, K_);
  PP_ = TpsNullSpace(AsEigen(ctrl_pts_));
}

void TpsRegistration::PerformTransform(const vnl_vector<double>& x) {
  SetAffineAndTps(x);
  const PointSet<double> weights = PP_ * Tps();
  auto moved = AsEigen(transformed_model_);
  moved.noalias() = AsEigen(model_) * Affine().bottomRows(d_);
  moved.rowwise() += Affine().row(0);
  moved.noalias() += U_ * weights;
}

double TpsRegistration::BendingEnergy() {
  // trace(W' K W), for the kernel weights W.
  const PointSet<double> weights = PP_ * Tps();
  const PointSet<double> K_weights = K_ * weights;
  return weights.cwiseProduct(K_weights).sum();
}

void TpsRegistration::ComputeGradient(const double lambda, const vnl_matrix<double>& gradient,
                                      vnl_matrix<double>& grad_all) {
  const auto grad_model = AsEigen(gradient);
  auto grad = AsEigen(grad_all);
  grad.row(0) = grad_model.colwise().sum();
  grad.middleRows(1, d_).noalias() = AsEigen(model_).transpose() * grad_model;
  PointSet<double> grad_weights = U_.transpose() * grad_model;
  if (lambda > 0) {
    const PointSet<double> weights = PP_ * Tps();
    grad_weights.noalias() += (2 * lambda) * (K_ * weights);
  }
  grad.bottomRows(n_ - d_ - 1).noalias() = PP_.transpose() * grad_weights;
}

void TpsRegistration::SaveResults(const std::string& config_file,
                                  const vnl_vector<double>& params) {
  SaveElapsedTime(config_file);

  const std::string final_affine_file =
      gmmreg::GetConfigString(common_section_, "final_affine", "", config_file);
  const std::string final_tps_file =
      gmmreg::GetConfigString(common_section_, "final_tps", "", config_file);
  const std::string transformed_file =
      gmmreg::GetConfigString(common_section_, "transformed_model", "", config_file);

  SaveTransformed(transformed_file.c_str(), params, config_file);
  vnl_matrix<double> affine, tps;
  CopyToVnl(Affine(), affine);
  CopyToVnl(Tps(), tps);
  SaveMatrixToAsciiFile(final_affine_file.c_str(), affine);
  SaveMatrixToAsciiFile(final_tps_file.c_str(), tps);
}

void TpsRegistration::PrepareOwnOptions(const std::string& config_file) {
  MultiScaleOptions(config_file);
  ParseTokens(gmmreg::GetConfigString(section_, "lambda", "", config_file), kListDelimiters,
              &lambdas_);
  if (lambdas_.size() < level_) {
    std::cerr << " Need more 'lambda' parameters. " << std::endl;
    exit(1);
  }
  ParseTokens(gmmreg::GetConfigString(section_, "fix_affine", "", config_file), kListDelimiters,
              &fix_affine_levels_);
  if (fix_affine_levels_.size() < level_) {
    std::cerr << " Need more 'fixed_affine' parameters. " << std::endl;
    exit(1);
  }
}

// The optimizer's vector holds the rows of params_ one after another, without
// the affine rows when those are fixed.
void TpsRegistration::SetParam(vnl_vector<double>& x0) {
  x0.set_size(func_->get_number_of_unknowns());
  AsPointSet(x0, d_) = params_.bottomRows(x0.size() / d_);
}

void TpsRegistration::SetAffineAndTps(const vnl_vector<double>& x) {
  params_.bottomRows(x.size() / d_) = AsPointSet(x, d_);
}

}  // namespace gmmreg
