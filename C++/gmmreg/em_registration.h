#ifndef GMMREG_EM_REGISTRATION_H_
#define GMMREG_EM_REGISTRATION_H_

#include "gmmreg/registration_base.h"
#include "gmmreg/utils/eigen_types.h"

namespace gmmreg {

class EmRegistration : public RegistrationBase {
 public:
  EmRegistration() : eps_(0.0000000001) { section_ = "GMMREG_EM"; }

  // Set initial displacement params directly (no file needed).
  // params: n x d matrix (zero = identity displacement). Returns -1, changing
  // nothing, if it has another shape.
  // Call after Prepare() so that n_ and d_ are known.
  int SetInitParams(const vnl_matrix<double>& params);

 private:
  void StartRegistration(vnl_vector<double>&) override;
  void ApplyInitParams(const RegistrationInput&) override;
  int SetInitParams(const std::string& config_file) override;
  void SaveResults(const std::string& config_file, const vnl_vector<double>&) override;
  int PrepareInput(const std::string& config_file) override;
  void PerformTransform(const vnl_vector<double>&) override;
  void ComputeGradient(const double lambda, const vnl_matrix<double>& gradient,
                       vnl_matrix<double>& grad_all) override {};
  void PrepareOwnOptions(const std::string& config_file) override;
  virtual double UpdateParam() = 0;

 protected:
  double BendingEnergy() override;

  // The displacement of the model is basis_ (m x n) times params_ (n x d).
  DenseMatrix<double> basis_;
  PointSet<double> params_;
  // The bending energy's matrix, for the last kernel_.rows() rows of params_.
  DenseMatrix<double> kernel_;
  double em_tol_, tol_, beta_, anneal_;
  int max_iter_, max_em_iter_, outliers_;
  // From the E step (ComputePStats): p1_[i] = sum_j P(i, j), py_ = P * scene.
  vnl_vector<double> p1_;
  vnl_matrix<double> py_;
  double eps_;
};

class EmTpsRegistration : public EmRegistration {
 private:
  // basis_ is [1 model G], with G the TPS kernel in the null space basis:
  // params_ holds d + 1 affine rows, then the TPS coefficients.
  auto G() const { return basis_.rightCols(n_ - d_ - 1); }

  // Rows of P * scene divided by the row sums of P; a row whose sum is at
  // most eps_ keeps its previous value.
  PointSet<double> nPY_;
  // [1 model] = Q1 R, with orthonormal columns in Q1 (m x (d + 1)).
  DenseMatrix<double> Q1_, invR_;
  // The TPS coefficients as a linear function of nPY_, (n - d - 1) x m.
  DenseMatrix<double> invG_;

  void PrepareBasisKernel() override;
  double UpdateParam() override;
};

class EmGrbfRegistration : public EmRegistration {
 private:
  void PrepareBasisKernel() override;
  double UpdateParam() override;
};

}  // namespace gmmreg

#endif  // GMMREG_EM_REGISTRATION_H_
