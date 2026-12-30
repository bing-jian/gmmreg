#include "gmmreg/grbf_registration.h"

#include <assert.h>
#include <vnl/algo/vnl_lbfgs.h>
#include <vnl/algo/vnl_qr.h>
#include <vnl/vnl_matrix.h>
#include <vnl/vnl_trace.h>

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

int GrbfRegistration::SetInitParams(const std::string& config_file) {
  const std::string init_grbf_file =
      gmmreg::GetConfigString(common_section_, "init_grbf", "", config_file);
  SetInitGrbf(init_grbf_file.c_str());
  param_all_.set_size(n_, d_);
  return 0;
}

int GrbfRegistration::SetInitGrbf(const char* filename) {
  if (strlen(filename) == 0) {
    assert(n_ > 0);
    assert(d_ > 0);
    param_grbf_.set_size(n_, d_);
    param_grbf_.fill(0);
    return 0;
  } else {
    std::ifstream infile(filename, std::ios_base::in);
    param_grbf_.read_ascii(infile);
    assert(param_grbf_.cols() == d_);
    assert(param_grbf_.rows() == n_);
    return 1;
  }
}

void GrbfRegistration::PrepareBasisKernel() {
  ComputeGaussianKernel(model_, ctrl_pts_, basis_, kernel_, beta_);
}

void GrbfRegistration::PerformTransform(const vnl_vector<double>& x) {
  SetGrbf(x);
  transformed_model_ = model_ + basis_ * param_grbf_;
}

double GrbfRegistration::BendingEnergy() {
  return vnl_trace(param_grbf_.transpose() * kernel_ * param_grbf_);
}

void GrbfRegistration::ComputeGradient(double lambda, const vnl_matrix<double>& gradient,
                                       vnl_matrix<double>& grad_all) {
  grad_all = basis_.transpose() * gradient;
  if (lambda > 0) {
    grad_all += 2 * lambda * kernel_ * param_grbf_;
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
  SaveMatrixToAsciiFile(final_grbf_file.c_str(), param_grbf_);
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

void GrbfRegistration::SetParam(vnl_vector<double>& x0) {
  int k = 0;
  x0.set_size(func_->get_number_of_unknowns());
  x0.fill(0);
  for (unsigned int i = 0; i < param_grbf_.rows(); ++i) {
    for (int j = 0; j < d_; ++j, ++k) {
      x0[k] = param_grbf_(i, j);
    }
  }
}

void GrbfRegistration::SetGrbf(const vnl_vector<double>& x) {
  /* reshape x, assuming x is row major; */
  int rows_x = x.size() / d_;
  for (int i = 0, k = 0; i < rows_x; ++i) {
    for (int j = 0; j < d_; ++j, ++k) {
      param_grbf_(i, j) = x[k];
    }
  }
}

}  // namespace gmmreg
