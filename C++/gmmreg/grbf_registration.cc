#include "gmmreg/grbf_registration.h"

#include <vnl/algo/vnl_lbfgs.h>
#include <vnl/vnl_matrix.h>

#include <fstream>
#include <iostream>

#include "gmmreg/utils/io_utils.h"
#include "gmmreg/utils/misc_utils.h"
#include "gmmreg/utils/rbf_utils.h"
#include "gmmreg/utils/vnl_eigen.h"

namespace gmmreg {

int GrbfRegistration::PrepareInput(const std::string& config_file) {
  if (RegistrationBase::PrepareInput(config_file) < 0) return -1;
  const std::string ctrl_pts_file =
      gmmreg::GetConfigString(common_section_, "ctrl_pts", "", config_file);
  if (SetCtrlPts(ctrl_pts_file.c_str()) < 0) {
    // TODO(bing-jian): compute the ctrl pts on the fly
    return -1;
  }
  beta_ = gmmreg::GetConfigDouble(section_, "beta", 1, config_file);
  return 0;
}

void GrbfRegistration::StartRegistration(vnl_vector<double>& params) {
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
  }
}

void GrbfRegistration::ApplyInitParams(const RegistrationInput& input) {
  if (input.init_grbf.rows() > 0) {
    SetInitParams(input.init_grbf);  // public matrix overload
  } else {
    SetInitParams("");  // file-based path with empty name → zero grbf params
  }
}

int GrbfRegistration::SetInitParams(const vnl_matrix<double>& grbf) {
  if (grbf.rows() != n_ || grbf.cols() != d_) {
    std::cerr << "The initial GRBF parameters must be " << n_ << " x " << d_ << "." << std::endl;
    return -1;
  }
  params_ = AsEigen(grbf);
  return 0;
}

int GrbfRegistration::SetInitParams(const std::string& config_file) {
  vnl_matrix<double> grbf(n_, d_, 0.0);  // the default: no displacement
  const std::string init_grbf_file =
      gmmreg::GetConfigString(common_section_, "init_grbf", "", config_file);
  if (!init_grbf_file.empty() && LoadMatrixFromTxt(init_grbf_file.c_str(), grbf) < 0) {
    return -1;
  }
  return SetInitParams(grbf);
}

void GrbfRegistration::PrepareBasisKernel() {
  ComputeGaussianKernel(AsEigen(model_), AsEigen(ctrl_pts_), G_, K_, beta_);
}

void GrbfRegistration::PerformTransform(const vnl_vector<double>& x) {
  params_ = AsPointSet(x, d_);
  auto moved = AsEigen(transformed_model_);
  moved = AsEigen(model_);
  moved.noalias() += G_ * params_;
}

double GrbfRegistration::BendingEnergy() {
  // trace(W' K W), for the weights W.
  const PointSet<double> K_weights = K_ * params_;
  return params_.cwiseProduct(K_weights).sum();
}

void GrbfRegistration::ComputeGradient(double lambda, const vnl_matrix<double>& gradient,
                                       vnl_matrix<double>& grad_all) {
  auto grad = AsEigen(grad_all);
  grad.noalias() = G_.transpose() * AsEigen(gradient);
  if (lambda > 0) {
    grad.noalias() += (2 * lambda) * (K_ * params_);
  }
}

void GrbfRegistration::SaveResults(const std::string& config_file,
                                   const vnl_vector<double>& params) {
  SaveElapsedTime(config_file);

  const std::string final_grbf_file =
      gmmreg::GetConfigString(common_section_, "final_grbf", "", config_file);
  const std::string transformed_file =
      gmmreg::GetConfigString(common_section_, "transformed_model", "", config_file);
  SaveTransformed(transformed_file.c_str(), params, config_file);
  vnl_matrix<double> grbf;
  CopyToVnl(params_, grbf);
  SaveMatrixToAsciiFile(final_grbf_file.c_str(), grbf);
}

void GrbfRegistration::PrepareOwnOptions(const std::string& config_file) {
  MultiScaleOptions(config_file);
  ParseTokens(gmmreg::GetConfigString(section_, "lambda", "", config_file), kListDelimiters,
              &lambdas_);
  if (lambdas_.size() < level_) {
    std::cerr << " Need more 'lambda' parameters. " << std::endl;
    exit(1);
  }
}

// The optimizer's vector holds the rows of params_ one after another.
void GrbfRegistration::SetParam(vnl_vector<double>& x0) {
  x0.set_size(func_->get_number_of_unknowns());
  AsPointSet(x0, d_) = params_;
}

}  // namespace gmmreg
