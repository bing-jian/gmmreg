#include "gmmreg/tps_registration.h"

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

int TpsRegistration::SetInitParams(const std::string& config_file) {
  const std::string init_affine_file =
      gmmreg::GetConfigString(common_section_, "init_affine", "", config_file);
  SetInitAffine(init_affine_file.c_str());
  const std::string init_tps_file =
      gmmreg::GetConfigString(common_section_, "init_tps", "", config_file);
  SetInitTps(init_tps_file.c_str());
  param_all_.set_size(n_, d_);
  param_all_.update(param_affine_);
  param_all_.update(param_tps_, d_ + 1);
  return 0;
}

int TpsRegistration::SetInitAffine(const char* filename) {
  if (strlen(filename) == 0) {
    // set default affine parameters from identity transform
    assert(d_ > 0);
    param_affine_.set_size(d_ + 1, d_);
    // the first row is for translation
    param_affine_.fill(0);
    // the next dxd matrix is for affine matrix
    vnl_matrix<double> id;
    id.set_size(d_, d_);
    id.set_identity();
    param_affine_.update(id, 1);
    return 0;
  } else {
    std::ifstream infile(filename);
    param_affine_.read_ascii(infile);
    assert(param_affine_.cols() == d_);
    assert(param_affine_.rows() == (d_ + 1));
    return 1;
  }
}

int TpsRegistration::SetInitTps(const char* filename) {
  if (strlen(filename) == 0) {
    assert(n_ - d_ - 1 > 0);
    assert(d_ > 0);
    param_tps_.set_size(n_ - d_ - 1, d_);
    param_tps_.fill(0);
    return 0;
  } else {
    std::ifstream infile(filename, std::ios_base::in);
    param_tps_.read_ascii(infile);
    assert(param_tps_.cols() == d_);
    assert(param_tps_.rows() == (n_ - d_ - 1));
    return 1;
  }
}

void TpsRegistration::PrepareBasisKernel() {
  // TODO(bing-jian): detect singularity of the data
  ComputeTPSKernel(model_, ctrl_pts_, U_, K_);
  U_transpose_ = U_.transpose();
  vnl_matrix<double> Pm;
  Pm.set_size(m_, d_ + 1);
  Pm.set_column(0, 1);
  Pm.update(model_, 0, 1);

  vnl_matrix<double> Pn;
  Pn.set_size(n_, d_ + 1);
  Pn.set_column(0, 1);
  Pn.update(ctrl_pts_, 0, 1);
  // Could use SVD(Pn), but vnl's SVD is an ``economy-size'' SVD
  // vnl_svd<double> SVD(Pn.transpose());
  // vnl_matrix<double> VV = SVD.V();
  // std::cout << VV.rows() << " " << VV.cols() << std::endl;

  vnl_qr<double> qr(Pn);
  vnl_matrix<double> V = qr.Q();
  PP_ = V.extract(n_, n_ - d_ - 1, 0, d_ + 1);
  PP_transpose_ = PP_.transpose();
#ifdef PRE_COMPUTE_TPS_BASIS_AND_KERNEL
  basis_.set_size(m_, n_);
  basis_.update(Pm);
  basis_.update(U_ * PP_, 0, d_ + 1);
  kernel_ = PP_transpose_ * K_ * PP_;
#endif
}

void TpsRegistration::PerformTransform(const vnl_vector<double>& x) {
  SetAffineAndTps(x);
#ifdef PRE_COMPUTE_TPS_BASIS_AND_KERNEL
  transformed_model_ = basis_ * param_all_;
#else
  transformed_model_ = model_ * param_affine_.extract(d_, d_, 1, 0);
  vnl_matrix<double> ones;
  ones.set_size(m_, 1);
  ones.fill(1.0);
  vnl_matrix<double> translation = param_affine_.extract(1, d_, 0, 0);
  transformed_model_ += ones * translation;
  transformed_model_ += U_ * (PP_ * param_tps_);
#endif
}

double TpsRegistration::BendingEnergy() {
#ifdef PRE_COMPUTE_TPS_BASIS_AND_KERNEL
  return vnl_trace(param_tps_.transpose() * kernel_ * param_tps_);
#else
  vnl_matrix<double> tmp = PP_ * param_tps_;
  return vnl_trace(tmp.transpose() * K_ * tmp);
#endif
}

void TpsRegistration::ComputeGradient(const double lambda, const vnl_matrix<double>& gradient,
                                      vnl_matrix<double>& grad_all) {
  grad_all.fill(0);
#ifdef PRE_COMPUTE_TPS_BASIS_AND_KERNEL
  if (lambda > 0) {
    grad_all.update(2 * lambda * kernel_ * param_tps_, d_ + 1);
  }
  grad_all += basis_.transpose() * gradient;
#else
  vnl_matrix<double> ones;
  ones.set_size(1, m_);
  ones.fill(1.0);
  vnl_matrix<double> grad_translation = ones * gradient;
  vnl_matrix<double> grad_linear = model_.transpose() * gradient;
  vnl_matrix<double> grad_tps = PP_transpose_ * (U_transpose_ * gradient);

  if (lambda > 0) {
    grad_tps += 2 * lambda * PP_transpose_ * (K_ * (PP_ * param_tps_));
  }
  grad_all.update(grad_translation, 0);
  grad_all.update(grad_linear, 1);
  grad_all.update(grad_tps, d_ + 1);
#endif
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
  SaveMatrixToAsciiFile(final_affine_file.c_str(), param_affine_);
  SaveMatrixToAsciiFile(final_tps_file.c_str(), param_tps_);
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

void TpsRegistration::SetParam(vnl_vector<double>& x0) {
  int k = 0;
  x0.set_size(func_->get_number_of_unknowns());
  x0.fill(0);
  if (!func_->GetFixAffine()) {  // x0 includes affine
    for (int i = 0; i < param_affine_.rows(); ++i) {
      for (int j = 0; j < d_; ++j, ++k) {
        x0[k] = param_affine_(i, j);
      }
    }
  }
  for (int i = 0; i < param_tps_.rows(); ++i) {
    for (int j = 0; j < d_; ++j, ++k) {
      x0[k] = param_tps_(i, j);
    }
  }
}

void TpsRegistration::SetAffineAndTps(const vnl_vector<double>& x) {
  /* reshape x, assuming x is row major; */
  int rows_x = x.size() / d_;
  if (func_->GetFixAffine()) {  // affine is given, x does not include affine
    param_all_.update(param_affine_);
    for (int i = 0, k = 0; i < rows_x; ++i) {
      for (int j = 0; j < d_; ++j, ++k) {
        param_tps_(i, j) = x[k];
      }
    }
    param_all_.update(param_tps_, d_ + 1);
  } else {  // affine is not given, x includes affine already
    for (int i = 0, k = 0; i < rows_x; ++i) {
      for (int j = 0; j < d_; ++j, ++k) {
        param_all_(i, j) = x[k];
      }
    }
    param_affine_ = param_all_.extract(d_ + 1, d_);
    param_tps_ = param_all_.extract(rows_x - d_ - 1, d_, d_ + 1);
  }
}

}  // namespace gmmreg
