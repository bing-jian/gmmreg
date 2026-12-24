#ifndef GMMREG_EM_REGISTRATION_H_
#define GMMREG_EM_REGISTRATION_H_

#include "gmmreg/registration_base.h"

namespace gmmreg {

class CoherentPointDrift : public Base {
 public:
  CoherentPointDrift(): eps_(0.0000000001) {
    strcpy(section_, "GMMREG_EM");
  }
  virtual ~CoherentPointDrift() {}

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
  int SetInitParams(const char*) override;
  void SaveResults(const char*, const vnl_vector<double>&) override;
  int PrepareInput(const char*) override;
  void PrepareParamGradient(bool);
  void PerformTransform(const vnl_vector<double>&) override;
  double BendingEnergy() override;
  void ComputeGradient(const double lambda,
      const vnl_matrix<double>& gradient,
      vnl_matrix<double>& grad_all) override {};
  void PrepareOwnOptions(const char*) override;
  virtual double UpdateParam() = 0;

 protected:
  vnl_matrix<double> basis_, param_all_;
  double EMtol, tol, beta_, anneal;
  int max_iter, max_em_iter, outliers;
  // From the E step (ComputePStats): p1_[i] = sum_j P(i, j), py_ = P * scene.
  vnl_vector<double> p1_;
  vnl_matrix<double> py_;
  double eps_;
};

class CoherentPointDriftTps: public CoherentPointDrift {
 private:
  vnl_matrix<double> tps_;
  vnl_matrix<double> affine_;
  // Rows of P * scene divided by the row sums of P; a row whose sum is at
  // most eps_ keeps its previous value.
  vnl_matrix<double> nPY_;
  vnl_matrix<double> G, Q1, R, invR, invG;

  void PrepareBasisKernel() override;
  double UpdateParam() override;
};

class CoherentPointDriftGrbf: public CoherentPointDrift {
 private:
  vnl_matrix<double> dPG;
  vnl_matrix<double> dPY0;
  vnl_matrix<double> Gtranspose, invG;

  void PrepareBasisKernel() override;
  double UpdateParam() override;
};

}  // namespace gmmreg

#endif  // GMMREG_EM_REGISTRATION_H_
