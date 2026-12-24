#ifndef GMMREG_GRBF_REGISTRATION_H_
#define GMMREG_GRBF_REGISTRATION_H_

#include <vector>

#include "gmmreg/registration_base.h"
#include "gmmreg/grbf_cost_function.h"

namespace gmmreg {

class GrbfRegistration: public Base {
 public:
  GrbfRegistration() {
    strcpy(section_, "GMMREG_OPT");
  }
  virtual ~GrbfRegistration() {
    delete func_;
  }

  // Set initial GRBF params directly (no file needed).
  // grbf: n x d matrix of zero-displacement weights.
  // Call after Prepare() so that n_ and d_ are known.
  void SetInitParams(const vnl_matrix<double>& grbf) {
    param_grbf_ = grbf;
    param_all_.set_size(n_, d_);
  }

 protected:
  GaussianRadialBasisFunc *func_;

 private:
  vnl_matrix<double> param_grbf_;
  vnl_matrix<double> basis_, param_all_;
  std::vector<float> v_beta;
  double beta_;
  std::vector<float> v_lambda;
  std::vector<int> v_affine;

  void StartRegistration(vnl_vector<double>&) override;
  void ApplyInitParams(const RegistrationInput&) override;
  int SetInitGrbf(const char* filename);
  void SetParam(vnl_vector<double>& x0);
  void SetGrbf(const vnl_vector<double>&);
  int SetInitParams(const char* filename) override;
  void SaveResults(const char* f_config, const vnl_vector<double>&) override;

  int PrepareInput(const char* input_config) override;
  void PrepareBasisKernel() override;
  void PrepareParamGradient(bool);
  void PerformTransform(const vnl_vector<double>&) override;
  double BendingEnergy() override;
  void ComputeGradient(const double lambda, const vnl_matrix<double>& gradient,
      vnl_matrix<double>& grad_all) override;
  void PrepareOwnOptions(const char* f_config) override;
};

class GrbfRegistration_L2: public GrbfRegistration {
 public:
  GrbfRegistration_L2(): GrbfRegistration() {
    func_ = new GaussianRadialBasisFunc_L2;
  }
};

class GrbfRegistration_KC: public GrbfRegistration {
 public:
  GrbfRegistration_KC(): GrbfRegistration() {
    func_ = new GaussianRadialBasisFunc_KC;
  }
};

}  // namespace gmmreg

#endif  // GMMREG_GRBF_REGISTRATION_H_
