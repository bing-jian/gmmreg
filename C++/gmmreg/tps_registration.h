#ifndef GMMREG_TPS_REGISTRATION_H_
#define GMMREG_TPS_REGISTRATION_H_

#include <memory>
#include <utility>
#include <vector>

#include "gmmreg/registration_base.h"
#include "gmmreg/tps_cost_function.h"

namespace gmmreg {

class TpsRegistration: public RegistrationBase {
 public:
  // Set initial TPS params directly (no file needed).
  // affine: (d+1) x d;  tps: (n-d-1) x d.
  // Call after Prepare() so that n_ and d_ are known.
  void SetInitParams(const vnl_matrix<double>& affine,
                     const vnl_matrix<double>& tps) {
    param_affine_ = affine;
    param_tps_    = tps;
    param_all_.set_size(n_, d_);
    param_all_.update(param_affine_);
    param_all_.update(param_tps_, d_ + 1);
  }

 protected:
  // `func` is the cost function (L2 or KC) this registration minimizes.
  explicit TpsRegistration(std::unique_ptr<TpsCostFunction> func)
      : func_(std::move(func)) {
    section_ = "GMMREG_OPT";
  }

  std::unique_ptr<TpsCostFunction> func_;

 private:
  vnl_matrix<double> param_affine_, param_tps_, param_all_;
#ifdef PRE_COMPUTE_TPS_BASIS_AND_KERNEL
  vnl_matrix<double> basis_;
#endif
  // Kept intermediate matrices in case we need to optimize
  // matrix chain multiplication.
  vnl_matrix<double> K_, U_, PP_, PP_transpose_, U_transpose_;

  std::vector<float> lambdas_;
  std::vector<int> fix_affine_levels_;

  void StartRegistration(vnl_vector<double>&) override;
  void ApplyInitParams(const RegistrationInput&) override;
  int SetInitAffine(const char* filename);
  int SetInitTps(const char* filename);
  void SetParam(vnl_vector<double>& x0);
  void SetAffineAndTps(const vnl_vector<double>&);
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

class TpsL2Registration: public TpsRegistration {
 public:
  TpsL2Registration()
      : TpsRegistration(std::make_unique<TpsL2CostFunction>()) {}
};

class TpsKcRegistration: public TpsRegistration {
 public:
  TpsKcRegistration()
      : TpsRegistration(std::make_unique<TpsKcCostFunction>()) {}
};

}  // namespace gmmreg
#endif  // GMMREG_TPS_REGISTRATION_H_
