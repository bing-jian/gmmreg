#ifndef GMMREG_GRBF_COST_FUNCTION_H_
#define GMMREG_GRBF_COST_FUNCTION_H_

#include "gmmreg/optimizer.h"
#include "gmmreg/registration_base.h"
#include "gmmreg/utils/gauss_terms.h"

namespace gmmreg {

class GrbfCostFunction : public CostFunction {
 public:
  GrbfCostFunction() = default;

  virtual double Eval(const double f1, const double f2, PointSet<double>& g1,
                      PointSet<double>& g2) = 0;
  double f(const Vector<double>& x) override;
  void gradf(const Vector<double>& x, Vector<double>& g) override;

  inline void SetBase(RegistrationBase* base) {
    this->base_ = base;
    this->m_ = base->m_;
    this->n_ = base->n_;
    this->d_ = base->d_;
    gradient1_.resize(m_, d_);
    gradient2_.resize(m_, d_);
    set_number_of_unknowns(n_ * d_);
  }
  inline void SetScale(const double scale) {
    this->scale_ = scale;
    gauss_terms_.Reset();  // re-decide hash grid vs k-d tree at the next f()
  }
  // Whether the hash grid may sum in single precision (HashGrid). Set before
  // SetScale.
  inline void SetSinglePrecision(const bool single) { gauss_terms_.set_single_precision(single); }
  // Whether to sum both Gauss terms on the GPU when this build and machine
  // can (GaussTerms::set_gpu); otherwise the CPU sums them.
  inline void SetGpu(const bool gpu) { gauss_terms_.set_gpu(gpu); }
  inline double GetScale() const { return this->scale_; }
  inline void SetLambda(const double lambda) { this->lambda_ = lambda; }
  inline double GetLambda() const { return this->lambda_; }
  void PrepareParamGradient();

 protected:
  RegistrationBase* base_;
  PointSet<double> gradient_;

 private:
  GaussTerms<double> gauss_terms_;
  double scale_, lambda_;
  int m_ = 0, n_ = 0, d_ = 0;
  PointSet<double> gradient1_, gradient2_, grad_all_;
};

class GrbfL2CostFunction : public GrbfCostFunction {
  double Eval(const double f1, const double f2, PointSet<double>& g1, PointSet<double>& g2);
};

class GrbfKcCostFunction : public GrbfCostFunction {
  double Eval(const double f1, const double f2, PointSet<double>& g1, PointSet<double>& g2);
};

}  // namespace gmmreg

#endif  // GMMREG_GRBF_COST_FUNCTION_H_
