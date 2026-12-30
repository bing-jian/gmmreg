#ifndef GMMREG_RIGID_REGISTRATION_H_
#define GMMREG_RIGID_REGISTRATION_H_

#include <memory>

#include "gmmreg/registration_base.h"
#include "gmmreg/rigid_cost_function.h"

namespace gmmreg {

class RigidRegistration : public RegistrationBase {
 public:
  RigidRegistration() { section_ = "GMMREG_OPT"; }

  // Set initial rigid params directly (no file needed).
  // 2-D: [tx, ty, theta];  3-D: [q1, q2, q3, q4, tx, ty, tz].
  void SetInitParams(const Vector<double>& params) { param_rigid_ = params; }

  // Return the estimated rigid transform as a (d+1)×(d+1) homogeneous matrix
  // in original (denormalized) coordinates: scene ≈ R * model + t.
  // Call after RunWithData() or RunRegistration().
  // Note: param_rigid_ (and the final_rigid output) stay in normalized
  // coordinates when normalize is on; only this matrix is denormalized.
  void GetTransformMatrix(PointSet<double>* matrix) const;

 private:
  Vector<double> param_rigid_;
  std::unique_ptr<RigidCostFunction> func_ = std::make_unique<RigidCostFunction>();

  bool NeedsCtrlPts() const override { return false; }
  bool SharedScaleNormalization() const override { return true; }
  void StartRegistration(Vector<double>&) override;
  void ApplyInitParams(const RegistrationInput&) override;
  int SetInitRigid(const char*);
  void SetParam(Vector<double>&);
  int SetInitParams(const std::string& config_file) override;
  void SaveResults(const std::string& config_file, const Vector<double>&) override;
  void PrepareBasisKernel() override {};
  void PrepareParamGradient(bool) {};
  void PerformTransform(const Vector<double>&) override;
  double BendingEnergy() override { return 0; };
  void ComputeGradient(double lambda, const PointSet<double>& gradient,
                       PointSet<double>& grad_all) override {};
  void PrepareOwnOptions(const std::string& config_file) override;
};

}  // namespace gmmreg

#endif  // GMMREG_RIGID_REGISTRATION_H_
