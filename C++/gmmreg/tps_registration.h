#ifndef GMMREG_TPS_REGISTRATION_H_
#define GMMREG_TPS_REGISTRATION_H_

#include <memory>
#include <utility>
#include <vector>

#include "gmmreg/registration_base.h"
#include "gmmreg/tps_cost_function.h"
#include "gmmreg/utils/eigen_types.h"

namespace gmmreg {

class TpsRegistration : public RegistrationBase {
 public:
  // Set initial TPS params directly (no file needed).
  // affine: (d+1) x d;  tps: (n-d-1) x d. Returns -1, changing nothing, if
  // they have other shapes.
  // Call after Prepare() so that n_ and d_ are known.
  int SetInitParams(const vnl_matrix<double>& affine, const vnl_matrix<double>& tps);

 protected:
  // `func` is the cost function (L2 or KC) this registration minimizes.
  explicit TpsRegistration(std::unique_ptr<TpsCostFunction> func) : func_(std::move(func)) {
    section_ = "GMMREG_OPT";
  }

  std::unique_ptr<TpsCostFunction> func_;

 private:
  // The parameters, n x d: d + 1 affine rows (the translation, then the linear
  // part), and n - d - 1 rows of TPS coefficients in the basis PP_.
  PointSet<double> params_;
  auto Affine() { return params_.topRows(d_ + 1); }
  auto Tps() { return params_.bottomRows(n_ - d_ - 1); }

  // The TPS kernels between the model and the control points (U, m x n) and
  // among the control points (K, n x n), and the null space basis PP. The
  // products below never form U * PP or PP' * K * PP.
  DenseMatrix<double> U_, K_, PP_;

  std::vector<float> lambdas_;
  std::vector<int> fix_affine_levels_;

  void StartRegistration(vnl_vector<double>&) override;
  void ApplyInitParams(const RegistrationInput&) override;
  void SetParam(vnl_vector<double>& x0);
  void SetAffineAndTps(const vnl_vector<double>&);
  int SetInitParams(const std::string& config_file) override;
  void SaveResults(const std::string& config_file, const vnl_vector<double>&) override;

  int PrepareInput(const std::string& config_file) override;
  void PrepareBasisKernel() override;
  void PerformTransform(const vnl_vector<double>&) override;
  double BendingEnergy() override;
  void ComputeGradient(const double lambda, const vnl_matrix<double>& gradient,
                       vnl_matrix<double>& grad_all) override;
  void PrepareOwnOptions(const std::string& config_file) override;
};

class TpsL2Registration : public TpsRegistration {
 public:
  TpsL2Registration() : TpsRegistration(std::make_unique<TpsL2CostFunction>()) {}
};

class TpsKcRegistration : public TpsRegistration {
 public:
  TpsKcRegistration() : TpsRegistration(std::make_unique<TpsKcCostFunction>()) {}
};

}  // namespace gmmreg
#endif  // GMMREG_TPS_REGISTRATION_H_
