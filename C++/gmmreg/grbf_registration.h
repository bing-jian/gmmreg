#ifndef GMMREG_GRBF_REGISTRATION_H_
#define GMMREG_GRBF_REGISTRATION_H_

#include <memory>
#include <utility>
#include <vector>

#include "gmmreg/grbf_cost_function.h"
#include "gmmreg/registration_base.h"
#include "gmmreg/utils/eigen_types.h"

namespace gmmreg {

class GrbfRegistration : public RegistrationBase {
 public:
  // Set initial GRBF params directly (no file needed).
  // grbf: n x d matrix of weights, zero for no displacement. Returns -1,
  // changing nothing, if it has another shape.
  // Call after Prepare() so that n_ and d_ are known.
  int SetInitParams(const vnl_matrix<double>& grbf);

 protected:
  // `func` is the cost function (L2 or KC) this registration minimizes.
  explicit GrbfRegistration(std::unique_ptr<GrbfCostFunction> func) : func_(std::move(func)) {
    section_ = "GMMREG_OPT";
  }

  std::unique_ptr<GrbfCostFunction> func_;

 private:
  PointSet<double> params_;  // the kernel weights, n x d
  // The Gaussian kernels between the model and the control points (G, m x n)
  // and among the control points (K, n x n).
  DenseMatrix<double> G_, K_;
  double beta_ = 1;  // Gaussian kernel width, the config key 'beta'
  std::vector<float> lambdas_;

  void StartRegistration(vnl_vector<double>&) override;
  void ApplyInitParams(const RegistrationInput&) override;
  void SetParam(vnl_vector<double>& x0);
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
