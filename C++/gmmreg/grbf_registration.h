#ifndef GMMREG_GRBF_REGISTRATION_H_
#define GMMREG_GRBF_REGISTRATION_H_

#include <vector>

#include "gmmreg/registration_base.h"
#include "gmmreg/grbf_cost_function.h"

namespace gmmreg {

class GrbfRegistration: public RegistrationBase {
 public:
  GrbfRegistration() {
    section_ = "GMMREG_OPT";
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
  GrbfCostFunction *func_;

 private:
  vnl_matrix<double> param_grbf_;
  vnl_matrix<double> basis_, param_all_;
  std::vector<float> betas_;
  double beta_;
  std::vector<float> lambdas_;
  std::vector<int> fix_affine_levels_;

  void StartRegistration(vnl_vector<double>&) override;
  void ApplyInitParams(const RegistrationInput&) override;
  int SetInitGrbf(const char* filename);
  void SetParam(vnl_vector<double>& x0);
  void SetGrbf(const vnl_vector<double>&);
  int SetInitParams(const std::string& config_file) override;
  void SaveResults(const std::string& config_file, const vnl_vector<double>&) override;

  int PrepareInput(const std::string& config_file) override;
  void PrepareBasisKernel() override;
  void PrepareParamGradient(bool);
  void PerformTransform(const vnl_vector<double>&) override;
  double BendingEnergy() override;
  void ComputeGradient(const double lambda, const vnl_matrix<double>& gradient,
      vnl_matrix<double>& grad_all) override;
  void PrepareOwnOptions(const std::string& config_file) override;
};

class GrbfL2Registration: public GrbfRegistration {
 public:
  GrbfL2Registration(): GrbfRegistration() {
    func_ = new GrbfL2CostFunction;
  }
};

class GrbfKcRegistration: public GrbfRegistration {
 public:
  GrbfKcRegistration(): GrbfRegistration() {
    func_ = new GrbfKcCostFunction;
  }
};

}  // namespace gmmreg

#endif  // GMMREG_GRBF_REGISTRATION_H_
