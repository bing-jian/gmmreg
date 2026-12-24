#ifndef GMMREG_EM_REGISTRATION_H_
#define GMMREG_EM_REGISTRATION_H_

#include "gmmreg/registration_base.h"

namespace gmmreg {

class EmRegistration : public RegistrationBase {
 public:
  EmRegistration(): eps_(0.0000000001) {
    section_ = "GMMREG_EM";
  }
  virtual ~EmRegistration() {}

  // Set initial displacement params directly (no file needed).
  // params: n x d matrix (zero = identity displacement).
  // Call after Prepare() so that n_ and d_ are known.
  void SetInitParams(const vnl_matrix<double>& params) {
    param_all_ = params;
  }

 private:
  void StartRegistration(vnl_vector<double>&) override;
  void ApplyInitParams(const RegistrationInput&) override;
  void SetParam(vnl_vector<double>&);
  int SetInitParams(const std::string& config_file) override;
  void SaveResults(const std::string& config_file, const vnl_vector<double>&) override;
  int PrepareInput(const std::string& config_file) override;
  void PrepareParamGradient(bool);
  void PerformTransform(const vnl_vector<double>&) override;
  double BendingEnergy() override;
  void ComputeGradient(const double lambda,
      const vnl_matrix<double>& gradient,
      vnl_matrix<double>& grad_all) override {};
  void PrepareOwnOptions(const std::string& config_file) override;
  virtual double UpdateParam() = 0;

 protected:
  vnl_matrix<double> basis_, param_all_;
  double em_tol_, tol_, beta_, anneal_;
  int max_iter_, max_em_iter_, outliers_;
  // From the E step (ComputePStats): p1_[i] = sum_j P(i, j), py_ = P * scene.
  vnl_vector<double> p1_;
  vnl_matrix<double> py_;
  double eps_;
};

class EmTpsRegistration: public EmRegistration {
 private:
  vnl_matrix<double> tps_;
  vnl_matrix<double> affine_;
  // Rows of P * scene divided by the row sums of P; a row whose sum is at
  // most eps_ keeps its previous value.
  vnl_matrix<double> nPY_;
  vnl_matrix<double> G_, Q1_, R_, invR_, invG_;

  void PrepareBasisKernel() override;
  double UpdateParam() override;
};

class EmGrbfRegistration: public EmRegistration {
 private:
  vnl_matrix<double> dPG_;
  vnl_matrix<double> dPY0_;
  vnl_matrix<double> G_transpose_, invG_;

  void PrepareBasisKernel() override;
  double UpdateParam() override;
};

}  // namespace gmmreg

#endif  // GMMREG_EM_REGISTRATION_H_
