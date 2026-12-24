#ifndef GMMREG_GRBF_REGISTRATION_H_
#define GMMREG_GRBF_REGISTRATION_H_

#include <memory>
#include <utility>
#include <vector>

#include "gmmreg/grbf_cost_function.h"
#include "gmmreg/registration_base.h"

namespace gmmreg {

class GrbfRegistration : public RegistrationBase {
 public:
  // Set initial GRBF params directly (no file needed).
  // grbf: n x d matrix of zero-displacement weights.
  // Call after Prepare() so that n_ and d_ are known.
  void SetInitParams(const vnl_matrix<double>& grbf) {
    param_grbf_ = grbf;
    param_all_.set_size(n_, d_);
  }

 protected:
  // `func` is the cost function (L2 or KC) this registration minimizes.
  explicit GrbfRegistration(std::unique_ptr<GrbfCostFunction> func) : func_(std::move(func)) {
    section_ = "GMMREG_OPT";
  }

  std::unique_ptr<GrbfCostFunction> func_;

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

class GrbfL2Registration : public GrbfRegistration {
 public:
  GrbfL2Registration() : GrbfRegistration(std::make_unique<GrbfL2CostFunction>()) {}
};

class GrbfKcRegistration : public GrbfRegistration {
 public:
  GrbfKcRegistration() : GrbfRegistration(std::make_unique<GrbfKcCostFunction>()) {}
};

}  // namespace gmmreg

#endif  // GMMREG_GRBF_REGISTRATION_H_
