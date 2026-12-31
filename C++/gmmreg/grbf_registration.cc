#include "gmmreg/grbf_registration.h"

#include <fstream>
#include <iostream>

#include "gmmreg/utils/io_utils.h"
#include "gmmreg/utils/misc_utils.h"
#include "gmmreg/utils/rbf_utils.h"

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

void GrbfRegistration::StartRegistration(Vector<double>& params) {
  LbfgsMinimizer minimizer(func_.get());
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
    minimizer.set_max_function_evals(max_func_evals_[k]);
    // Stop if the line search fails, unless this or an earlier level ran into
    // its limit on evaluations.
    if (!minimizer.Minimize(&params) && !minimizer.reached_max_evals()) {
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

int GrbfRegistration::SetInitParams(const PointSet<double>& grbf) {
  if (grbf.rows() != n_ || grbf.cols() != d_) {
    std::cerr << "The initial GRBF parameters must be " << n_ << " x " << d_ << "." << std::endl;
    return -1;
  }
  params_ = grbf;
  return 0;
}

int GrbfRegistration::SetInitParams(const std::string& config_file) {
  PointSet<double> grbf = PointSet<double>::Zero(n_, d_);  // the default: no displacement
  const std::string init_grbf_file =
      gmmreg::GetConfigString(common_section_, "init_grbf", "", config_file);
  if (!init_grbf_file.empty() && LoadMatrixFromTxt(init_grbf_file.c_str(), grbf) < 0) {
    return -1;
  }
  return SetInitParams(grbf);
}

void GrbfRegistration::PrepareBasisKernel() {
  ComputeGaussianKernel(model_, ctrl_pts_, G_, K_, beta_);
}

void GrbfRegistration::PerformTransform(const Vector<double>& x) {
  params_ = AsPointSet(x, d_);
  transformed_model_ = model_;
  transformed_model_.noalias() += G_ * params_;
}

double GrbfRegistration::BendingEnergy() {
  // trace(W' K W), for the weights W.
  const PointSet<double> K_weights = K_ * params_;
  return params_.cwiseProduct(K_weights).sum();
}

void GrbfRegistration::ComputeGradient(double lambda, const PointSet<double>& gradient,
                                       PointSet<double>& grad_all) {
  grad_all.noalias() = G_.transpose() * gradient;
  if (lambda > 0) {
    grad_all.noalias() += (2 * lambda) * (K_ * params_);
  }
}

void GrbfRegistration::SaveResults(const std::string& config_file, const Vector<double>& params) {
  SaveElapsedTime(config_file);

  const std::string final_grbf_file =
      gmmreg::GetConfigString(common_section_, "final_grbf", "", config_file);
  const std::string transformed_file =
      gmmreg::GetConfigString(common_section_, "transformed_model", "", config_file);
  SaveTransformed(transformed_file.c_str(), params, config_file);
  SaveMatrixToAsciiFile(final_grbf_file.c_str(), params_);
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
void GrbfRegistration::SetParam(Vector<double>& x0) {
  x0.resize(func_->get_number_of_unknowns());
  AsPointSet(x0, d_) = params_;
}

}  // namespace gmmreg
