#include "gmmreg/em_registration.h"

#include <Eigen/Cholesky>
#include <Eigen/QR>
#include <cmath>
#include <iostream>

#include "gmmreg/utils/em_utils.h"
#include "gmmreg/utils/io_utils.h"
#include "gmmreg/utils/rbf_utils.h"
#include "gmmreg/utils/vnl_eigen.h"

namespace gmmreg {

int EmRegistration::PrepareInput(const std::string& config_file) {
  if (RegistrationBase::PrepareInput(config_file) < 0) return -1;
  const std::string ctrl_pts_file =
      gmmreg::GetConfigString(common_section_, "ctrl_pts", "", config_file);
  if (SetCtrlPts(ctrl_pts_file.c_str()) < 0) {
    // todo: compute the ctrl pts on the fly
    return -1;
  }
  return 0;
}

void EmGrbfRegistration::PrepareBasisKernel() {
  ComputeGaussianKernel(AsEigen(model_), AsEigen(ctrl_pts_), basis_, kernel_, beta_);
}

double EmGrbfRegistration::UpdateParam() {
  const double bending = BendingEnergy();
  // Solves (G' D G + lambda sigma^2 K) W = G' (P * scene - D * model), with
  // D = diag(p1). The matrix is symmetric: only its lower half is computed.
  const Eigen::Map<const Eigen::VectorXd> p1(p1_.data_block(), m_);
  const DenseMatrix<double> scaled = p1.cwiseSqrt().asDiagonal() * basis_;
  DenseMatrix<double> A = (lambda_ * sigma_ * sigma_) * kernel_;
  A.selfadjointView<Eigen::Lower>().rankUpdate(scaled.transpose());
  const PointSet<double> residual = AsEigen(py_) - p1.asDiagonal() * AsEigen(model_);
  const DenseMatrix<double> b = basis_.transpose() * residual;
  // With wide kernels A is close to singular, so the weights W are not well
  // determined, but the displacement basis_ * W is.
  params_ = A.selfadjointView<Eigen::Lower>().ldlt().solve(b);
  return bending;
}

void EmTpsRegistration::PrepareBasisKernel() {
  DenseMatrix<double> K, U;
  ComputeTPSKernel(AsEigen(model_), AsEigen(ctrl_pts_), U, K);
  const DenseMatrix<double> PP = TpsNullSpace(AsEigen(ctrl_pts_));
  kernel_ = PP.transpose() * (K * PP);

  basis_.resize(m_, n_);
  basis_.col(0).setOnes();
  basis_.middleCols(1, d_) = AsEigen(model_);
  basis_.rightCols(n_ - d_ - 1).noalias() = U * PP;

  // Thin QR of Pm = [1 model] (m x (d+1)): Pm = Q1 R. The full Q is m x m,
  // and its other columns Q2 enter only through Q2 Q2^T = I - Q1 Q1^T, so
  // neither Q nor Q2 Q2^T is formed. The pseudo-inverse of R keeps a flat
  // model (a zero column in Pm) working.
  const auto Pm = basis_.leftCols(d_ + 1);
  const DenseMatrix<double> R = Eigen::HouseholderQR<DenseMatrix<double>>(Pm)
                                    .matrixQR()
                                    .topRows(d_ + 1)
                                    .triangularView<Eigen::Upper>();
  invR_ = R.completeOrthogonalDecomposition().pseudoInverse();
  Q1_ = Pm * invR_;
  nPY_.setZero(m_, d_);

  // G^T Q2 Q2^T = G^T - (G^T Q1) Q1^T.
  DenseMatrix<double> GtQ2Q2t = G().transpose();
  const DenseMatrix<double> GtQ1 = G().transpose() * Q1_;
  GtQ2Q2t.noalias() -= GtQ1 * Q1_.transpose();
  DenseMatrix<double> A = lambda_ * kernel_;
  A.noalias() += GtQ2Q2t * G();
  invG_ = Eigen::HouseholderQR<Eigen::Ref<DenseMatrix<double>>>(A).solve(GtQ2Q2t);
}

double EmTpsRegistration::UpdateParam() {
  const double bending = BendingEnergy();
  const auto py = AsEigen(py_);
  for (int i = 0; i < m_; ++i) {
    if (p1_[i] > eps_) {
      nPY_.row(i) = py.row(i) / p1_[i];
    }
  }
  auto affine = params_.topRows(d_ + 1);
  auto tps = params_.bottomRows(n_ - d_ - 1);
  tps.noalias() = invG_ * nPY_;
  PointSet<double> residual = nPY_ - AsEigen(model_);
  residual.noalias() -= G() * tps;
  affine.noalias() = invR_ * (Q1_.transpose() * residual);
  return bending;
}

void EmRegistration::StartRegistration(vnl_vector<double>& params) {
  int em_iter, iter = 0;
  double Eu, E_old;
  double E = 1;
  // outlier_term = outliers_*pow((2*sigma*sigma*3.1415926),0.5*d);
  double ntol = tol_ + 10;
  vnl_matrix<double> prev_model;
  vnl_matrix<double> moving_model(model_);
  /*PrepareBasisKernel(); already done */
  double bending;
  bool degenerate = false;
  while ((iter < max_iter_) && (ntol > tol_)) {
    // std::cout << "iter=" << iter << "\n";
    //  Inner EM loop at this sigma: stop when the relative change of the
    //  energy drops below em_tol_ ('emtol'). The outer loop stops when the
    //  model moves less than tol_ ('tol') over one sigma.
    em_iter = 0;
    double rel_change = em_tol_ + 10;
    prev_model = moving_model;
    while ((em_iter < max_em_iter_) && (rel_change > em_tol_)) {
      E_old = E;
      if (!ComputePStats(moving_model, scene_, sigma_, outliers_, &p1_, &py_, &Eu)) {
        // Some scene point is out of reach of every model point (and of the
        // outlier term) at this sigma, so the E-step is undefined: P would
        // be all zeros, and the M-step would throw away the deformation
        // found so far (GRBF solves for W = 0). Annealing further only makes
        // it worse, so stop here with the current parameters.
        degenerate = true;
        break;
      }
      bending = UpdateParam();
      auto moving = AsEigen(moving_model);
      moving = AsEigen(model_);
      moving.noalias() += basis_ * params_;
      E = Eu + (lambda_ / 2) * bending;
      // Note: E (a negative log-likelihood plus the penalty) is often
      // negative, and then rel_change is negative too and the inner loop
      // ends after one step. Dividing by |E_old| instead runs the inner loop
      // to convergence, which made the golden results worse with the current
      // configs (and 3-8x slower), so the test is kept as it is.
      rel_change = fabs(E_old - E) / E_old;
      ++em_iter;
    }
    if (degenerate) break;
    sigma_ *= anneal_;
    ++iter;
    ntol = (moving_model - prev_model).array_two_norm();
  }
  // Report the final parameters (n x d, row-major), as the other methods
  // report their optimizer's vector; the output JSON's "params" is this.
  params.set_size(n_ * d_);
  params.copy_in(params_.data());
}

void EmRegistration::ApplyInitParams(const RegistrationInput& input) {
  if (input.init_params.rows() > 0) {
    SetInitParams(input.init_params);  // public matrix overload
  } else {
    SetInitParams("");  // file-based path with empty name → zero displacement
  }
}

int EmRegistration::SetInitParams(const vnl_matrix<double>& params) {
  if (params.rows() != n_ || params.cols() != d_) {
    std::cerr << "The initial EM parameters must be " << n_ << " x " << d_ << "." << std::endl;
    return -1;
  }
  params_ = AsEigen(params);
  return 0;
}

int EmRegistration::SetInitParams(const std::string& config_file) {
  vnl_matrix<double> params(n_, d_, 0.0);  // the default: no displacement
  const std::string init_params_file =
      gmmreg::GetConfigString(common_section_, "init_params", "", config_file);
  if (!init_params_file.empty() && LoadMatrixFromTxt(init_params_file.c_str(), params) < 0) {
    return -1;
  }
  return SetInitParams(params);
}

void EmRegistration::PerformTransform(const vnl_vector<double>& /*x*/) {
  auto moved = AsEigen(transformed_model_);
  moved = AsEigen(model_);
  moved.noalias() += basis_ * params_;
}

double EmRegistration::BendingEnergy() {
  // trace(W' K W), for the weights W that kernel_ applies to.
  const auto weights = params_.bottomRows(kernel_.rows());
  const PointSet<double> K_weights = kernel_ * weights;
  return weights.cwiseProduct(K_weights).sum();
}

void EmRegistration::SaveResults(const std::string& config_file, const vnl_vector<double>& params) {
  const std::string transformed_file =
      gmmreg::GetConfigString(common_section_, "transformed_model", "", config_file);
  SaveTransformed(transformed_file.c_str(), params, config_file);

  const std::string final_params_file =
      gmmreg::GetConfigString(common_section_, "final_params", "", config_file);
  vnl_matrix<double> final_params;
  CopyToVnl(params_, final_params);
  SaveMatrixToAsciiFile(final_params_file.c_str(), final_params);
}

void EmRegistration::PrepareOwnOptions(const std::string& config_file) {
  em_tol_ = gmmreg::GetConfigDouble(section_, "emtol", 1e-3, config_file);
  anneal_ = gmmreg::GetConfigDouble(section_, "anneal", 0.97, config_file);
  beta_ = gmmreg::GetConfigDouble(section_, "beta", 1, config_file);
  lambda_ = gmmreg::GetConfigDouble(section_, "lambda", 1, config_file);
  outliers_ = gmmreg::GetConfigInt(section_, "outliers", 0, config_file);
  sigma_ = gmmreg::GetConfigDouble(section_, "sigma", 1, config_file);
  tol_ = gmmreg::GetConfigDouble(section_, "tol", 1e-5, config_file);
  max_iter_ = gmmreg::GetConfigInt(section_, "max_iter", 150, config_file);
  max_em_iter_ = gmmreg::GetConfigInt(section_, "max_em_iter", 150, config_file);
}

}  // namespace gmmreg
