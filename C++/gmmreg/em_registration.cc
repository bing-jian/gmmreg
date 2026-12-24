#include "gmmreg/em_registration.h"

#include <vnl/algo/vnl_qr.h>
#include <vnl/algo/vnl_svd.h>
#include <vnl/vnl_trace.h>

#include "gmmreg/utils/em_utils.h"
#include "gmmreg/utils/io_utils.h"
#include "gmmreg/utils/rbf_utils.h"

namespace gmmreg {

int EmRegistration::PrepareInput(const char* config_file) {
  if (RegistrationBase::PrepareInput(config_file) < 0) return -1;
  const std::string ctrl_pts_file =
      gmmreg::GetConfigString(common_section_, "ctrl_pts", nullptr, config_file);
  if (SetCtrlPts(ctrl_pts_file.c_str()) < 0) {
    //todo: compute the ctrl pts on the fly
    return -1;
  }
  return 0;
}

void EmGrbfRegistration::PrepareBasisKernel() {
  ComputeGaussianKernel(model_, ctrl_pts_, basis_, kernel_, beta_);
  G_transpose_ = basis_.transpose();
  dPG_.set_size(m_, n_);
  dPY0_.set_size(m_, d_);
  //vnl_qr<double> qr(Gtranspose*dPG+lambda*sigma*sigma*kernel); //, 1e-18);
  //invG = qr.inverse()*Gtranspose;
}

double EmGrbfRegistration::UpdateParam() {
  double bending = vnl_trace(param_all_.transpose() * kernel_ * param_all_);
  for (int i = 0; i < m_; ++i) {
    dPG_.set_row(i, p1_[i] * basis_.get_row(i));
    dPY0_.set_row(i, p1_[i] * model_.get_row(i));
  }
  vnl_qr<double> qr(G_transpose_ * dPG_ + lambda_ * sigma_ * sigma_ * kernel_); //, 1e-18);
  param_all_ = qr.solve(G_transpose_ * (py_ - dPY0_));
  //param_all = invG*(P*scene-dPY0);
  return bending;
}

void EmTpsRegistration::PrepareBasisKernel() {
  vnl_matrix<double> K, U;
  ComputeTPSKernel(model_, ctrl_pts_, U, K);

  //n = ctrl_pts.rows();
  vnl_matrix<double> Pn;
  Pn.set_size(n_, d_ + 1);
  Pn.set_column(0, 1);
  Pn.update(ctrl_pts_, 0, 1);
  vnl_qr<double> qr(Pn);
  vnl_matrix<double> V = qr.Q();
  vnl_matrix<double> PP = V.extract(n_, n_ - d_ - 1, 0, d_ + 1);
  kernel_ = PP.transpose() * K * PP;

  //m = model.rows();
  vnl_matrix<double> Pm;
  Pm.set_size(m_, d_ + 1);
  Pm.set_column(0, 1);
  Pm.update(model_, 0, 1);

  basis_.set_size(m_, n_);
  basis_.update(Pm);
  basis_.update(U * PP, 0, d_ + 1);

  G_ = U * PP;
  vnl_matrix<double> G_transpose;
  G_transpose = G_.transpose();

  // Thin QR of Pm (m x (d+1)): Pm = Q1 R. The full Q is m x m, and its
  // other columns Q2 enter only through Q2 Q2^T = I - Q1 Q1^T, so neither Q
  // nor Q2 Q2^T is formed.
  vnl_qr<double> qr_Pm(Pm);
  R_ = qr_Pm.R().extract(d_ + 1, d_ + 1);
  vnl_svd<double> svd(R_);
  invR_ = svd.inverse();
  Q1_ = Pm * invR_;
  nPY_.set_size(m_, d_);
  nPY_.fill(0);

  // G^T Q2 Q2^T = G^T - (G^T Q1) Q1^T.
  const vnl_matrix<double> GtQ2Q2t = G_.transpose() - (G_.transpose() * Q1_) * Q1_.transpose();
  vnl_qr<double> qr2(GtQ2Q2t * G_ + lambda_ * kernel_);
  invG_ = qr2.inverse() * GtQ2Q2t;
}

double EmTpsRegistration::UpdateParam() {
  tps_ = param_all_.extract(n_ - d_ -1, d_, d_ + 1,0);
  //std::cout << "before: tps " << tps.array_two_norm() << std::endl;
  double bending = vnl_trace(tps_.transpose() * kernel_ * tps_);
  //std::cout << "bending = " << bending << std::endl;
  for (int i = 0; i < m_; ++i) {
    if (p1_[i] > eps_) {
      nPY_.set_row(i, py_.get_row(i) / p1_[i]);
    }
  }
  tps_ = invG_ * nPY_;
  affine_ = invR_ * Q1_.transpose() * (nPY_ - model_ - G_ * tps_);
  param_all_.update(affine_);
  param_all_.update(tps_, d_+1);
  //std::cout << "after: tps" << tps.array_two_norm() << std::endl;
  return bending;
}

void EmRegistration::StartRegistration(vnl_vector<double>& params) {
  int em_iter, iter = 0;
  double Eu, E_old;
  double E = 1;
  //outlier_term = outliers_*pow((2*sigma*sigma*3.1415926),0.5*d);
  double ntol = tol_ + 10;
  vnl_matrix<double> dP;
  vnl_matrix<double> prev_model;
  vnl_matrix<double> moving_model(model_);
  //vnl_matrix<double> eye(n,n);
  //eye.set_identity();
  /*PrepareBasisKernel(); already done */
  double bending;
  //column_sum.set_size(s);
  while ((iter < max_iter_) && (ntol > tol_)) {
    //std::cout << "iter=" << iter << "\n";
    // Inner EM loop at this sigma: stop when the relative change of the
    // energy drops below em_tol_ ('emtol'). The outer loop stops when the
    // model moves less than tol_ ('tol') over one sigma.
    em_iter = 0;
    double rel_change = em_tol_ + 10;
    prev_model = moving_model;
    while ((em_iter < max_em_iter_) && (rel_change > em_tol_)) {
      //std::cout << "EMiter="<<em_iter<< "\t";
      //std::cout << "E="<<E<<"\t";
      //std::cout << "sigma="<<sigma<<std::endl;
      E_old = E;
      ComputePStats(moving_model, scene_, sigma_, outliers_, &p1_, &py_, &Eu);
      bending = UpdateParam();
      moving_model = model_ + basis_ * param_all_;
      E = Eu + (lambda_ / 2) * bending;
      rel_change = fabs(E_old - E) / E_old;
      ++em_iter;
    }
    sigma_ *= anneal_;
    ++iter;
    ntol = (moving_model - prev_model).array_two_norm();
  }
  // Report the final parameters (n x d, row-major), as the other methods
  // report their optimizer's vector; the output JSON's "params" is this.
  params.set_size(n_ * d_);
  params.copy_in(param_all_.data_block());
}

void EmRegistration::ApplyInitParams(const RegistrationInput& input) {
  if (input.init_params.rows() > 0) {
    SetInitParams(input.init_params);  // public matrix overload
  } else {
    SetInitParams("");  // file-based path with empty name → zero displacement
  }
}

int EmRegistration::SetInitParams(const char* config_file) {
  const std::string init_params_file =
      gmmreg::GetConfigString(common_section_, "init_params", nullptr, config_file);
  if (init_params_file.empty()) {
    assert(n_ > 0);
    assert(d_ > 0);
    param_all_.set_size(n_, d_);
    param_all_.fill(0);
    return 0;
  } else {
    std::ifstream infile(init_params_file.c_str(), std::ios_base::in);
    param_all_.read_ascii(infile);
    assert(param_all_.cols() == d_);
    assert(param_all_.rows() == n_);
    return 1;
  }
}

void EmRegistration::PerformTransform(const vnl_vector<double> &x) {
  transformed_model_ = model_ + basis_ * param_all_;
  //transformed_model = basis*param_all;
}

double EmRegistration::BendingEnergy() {
  return vnl_trace(param_all_.transpose() * kernel_ * param_all_);
}

void EmRegistration::SaveResults(const char* config_file,
    const vnl_vector<double>& params) {
  const std::string transformed_file =
      gmmreg::GetConfigString(common_section_, "transformed_model", nullptr, config_file);
  SaveTransformed(transformed_file.c_str(), params, config_file);

  const std::string final_params_file =
      gmmreg::GetConfigString(common_section_, "final_params", nullptr, config_file);
  SaveMatrixToAsciiFile(final_params_file.c_str(), param_all_);
}

void EmRegistration::PrepareOwnOptions(const char* config_file) {
  char s_em_tol[60] = {0}, s_anneal[60] = {0}, s_beta[60] = {0};
  char s_lambda[60] = {0}, s_outliers[60] = {0}, s_sigma[60] = {0};
  char s_tol[60] = {0}, s_viz[60] = {0};
  gmmreg::GetConfigString(section_, "emtol", "1e-3", s_em_tol, 60, config_file);
  em_tol_ = atof(s_em_tol);
  gmmreg::GetConfigString(section_, "anneal", "0.97", s_anneal, 60, config_file);
  anneal_ = atof(s_anneal);
  gmmreg::GetConfigString(section_, "beta", "1", s_beta, 60, config_file);
  beta_ = atof(s_beta);
  gmmreg::GetConfigString(section_, "lambda", "1", s_lambda, 60, config_file);
  lambda_ = atof(s_lambda);
  gmmreg::GetConfigString(section_, "outliers", "0", s_outliers, 60, config_file);
  outliers_ = atoi(s_outliers);
  gmmreg::GetConfigString(section_, "sigma", "1", s_sigma, 60, config_file);
  sigma_ = atof(s_sigma);
  gmmreg::GetConfigString(section_, "tol", "1e-5", s_tol, 60, config_file);
  tol_ = atof(s_tol);
  max_iter_ = gmmreg::GetConfigInt(section_, "max_iter", 150, config_file);
  max_em_iter_ = gmmreg::GetConfigInt(section_, "max_em_iter", 150, config_file);
}

}  // namespace gmmreg
