#include "gmmreg/tps_registration.h"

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

void TpsRegistration::StartRegistration(Vector<double>& params) {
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
    bool fix_affine = (fix_affine_levels_[k] == 1);
    func_->SetFixAffine(fix_affine);
    func_->PrepareParamGradient();
    SetParam(params);
    minimizer.set_max_function_evals(max_func_evals_[k]);
    // Stop if the line search fails, unless this or an earlier level ran into
    // its limit on evaluations.
    if (!minimizer.Minimize(&params) && !minimizer.reached_max_evals()) {
      break;
    }
    double fxval = func_->f(params);
    std::cout << "Cost function minimized to " << fxval << std::endl
              << "# of iterations: " << minimizer.num_iterations() << ", "
              << "# of evaluations: " << minimizer.num_evaluations() << std::endl;
  }
}

void TpsRegistration::ApplyInitParams(const RegistrationInput& input) {
  if (input.init_affine.rows() > 0 && input.init_tps.rows() > 0) {
    SetInitParams(input.init_affine, input.init_tps);  // public matrix overload
  } else {
    SetInitParams("");  // file-based path with empty name → identity affine + zero tps
  }
}

int TpsRegistration::SetInitParams(const PointSet<double>& affine, const PointSet<double>& tps) {
  if (affine.rows() != d_ + 1 || affine.cols() != d_ || tps.rows() != n_ - d_ - 1 ||
      tps.cols() != d_) {
    std::cerr << "The initial affine and TPS parameters must be " << d_ + 1 << " x " << d_
              << " and " << n_ - d_ - 1 << " x " << d_ << "." << std::endl;
    return -1;
  }
  params_.resize(n_, d_);
  Affine() = affine;
  Tps() = tps;
  return 0;
}

int TpsRegistration::SetInitParams(const std::string& config_file) {
  if (n_ <= d_ + 1) {
    std::cerr << "TPS registration needs more than " << d_ + 1 << " control points." << std::endl;
    return -1;
  }
  // The defaults: the identity transform.
  PointSet<double> affine = PointSet<double>::Zero(d_ + 1, d_);
  PointSet<double> tps = PointSet<double>::Zero(n_ - d_ - 1, d_);
  affine.bottomRows(d_).setIdentity();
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
  ComputeTPSKernel(model_, ctrl_pts_, U_, K_);
  PP_ = TpsNullSpace(ctrl_pts_);
}

void TpsRegistration::PerformTransform(const Vector<double>& x) {
  SetAffineAndTps(x);
  const PointSet<double> weights = PP_ * Tps();
  PointSet<double>& moved = transformed_model_;
  moved.noalias() = model_ * Affine().bottomRows(d_);
  moved.rowwise() += Affine().row(0);
  moved.noalias() += U_ * weights;
}

double TpsRegistration::BendingEnergy() {
  // trace(W' K W), for the kernel weights W.
  const PointSet<double> weights = PP_ * Tps();
  const PointSet<double> K_weights = K_ * weights;
  return weights.cwiseProduct(K_weights).sum();
}

void TpsRegistration::ComputeGradient(const double lambda, const PointSet<double>& gradient,
                                      PointSet<double>& grad_all) {
  grad_all.row(0) = gradient.colwise().sum();
  grad_all.middleRows(1, d_).noalias() = model_.transpose() * gradient;
  PointSet<double> grad_weights = U_.transpose() * gradient;
  if (lambda > 0) {
    const PointSet<double> weights = PP_ * Tps();
    grad_weights.noalias() += (2 * lambda) * (K_ * weights);
  }
  grad_all.bottomRows(n_ - d_ - 1).noalias() = PP_.transpose() * grad_weights;
}

void TpsRegistration::SaveResults(const std::string& config_file, const Vector<double>& params) {
  SaveElapsedTime(config_file);

  const std::string final_affine_file =
      gmmreg::GetConfigString(common_section_, "final_affine", "", config_file);
  const std::string final_tps_file =
      gmmreg::GetConfigString(common_section_, "final_tps", "", config_file);
  const std::string transformed_file =
      gmmreg::GetConfigString(common_section_, "transformed_model", "", config_file);

  SaveTransformed(transformed_file.c_str(), params, config_file);
  SaveMatrixToAsciiFile<double>(final_affine_file.c_str(), Affine());
  SaveMatrixToAsciiFile<double>(final_tps_file.c_str(), Tps());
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
void TpsRegistration::SetParam(Vector<double>& x0) {
  x0.resize(func_->get_number_of_unknowns());
  AsPointSet(x0, d_) = params_.bottomRows(x0.size() / d_);
}

void TpsRegistration::SetAffineAndTps(const Vector<double>& x) {
  params_.bottomRows(x.size() / d_) = AsPointSet(x, d_);
}

}  // namespace gmmreg
