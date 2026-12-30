#ifndef GMMREG_RIGID_COST_FUNCTION_H_
#define GMMREG_RIGID_COST_FUNCTION_H_

#include <vnl/vnl_matrix.h>
#include <vnl/vnl_vector.h>

#include <memory>

#include "gmmreg/cuda/gauss_transform_cuda.h"
#include "gmmreg/optimizer.h"
#include "gmmreg/registration_base.h"
#include "gmmreg/utils/hash_grid.h"

namespace gmmreg {

class RigidCostFunction : public CostFunction {
 public:
  RigidCostFunction() = default;

  double Eval(const double&, vnl_matrix<double>*);

  double f(const vnl_vector<double>& x) override;
  void gradf(const vnl_vector<double>& x, vnl_vector<double>& g) override;

  inline void SetScale(const double scale) {
    this->scale_ = scale;
    this->use_grid_ = -1;  // re-decide hash grid vs k-d tree at the next f()
    this->gpu_scene_stale_ = true;
  }
  // Whether to sum on the GPU when this build and machine can
  // (gmmreg/cuda/gauss_transform_cuda.h); otherwise, or if that fails, the CPU sums.
  inline void SetGpu(const bool gpu) { gpu_ = gpu; }
  // Whether the hash grid may sum in single precision (HashGrid). Set before
  // SetScale.
  inline void SetSinglePrecision(const bool single) { grid_.set_single_precision(single); }
  inline double GetScale() const { return this->scale_; }

  inline void SetBase(RegistrationBase* base) {
    this->base_ = base;
    this->m_ = base->m_;
    this->d_ = base->d_;
    if (d_ == 2) {
      set_number_of_unknowns(3);
    } else if (d_ == 3) {
      set_number_of_unknowns(7);
    }
    gradient_.set_size(m_, d_);
  }

 private:
  RegistrationBase* base_;
  vnl_matrix<double> gradient_;

 private:
  double scale_;
  int m_, d_;
  // -1: undecided; 0: k-d tree sum; 1: hash grid sum. Fixed per scale level;
  // grid_ is built on the scene when the grid is chosen.
  int use_grid_ = -1;
  HashGrid<double> grid_;
  bool gpu_ = false, gpu_scene_stale_ = true;
  std::unique_ptr<CudaGaussTerms> gpu_terms_;
  // The GPU sum into energy and gradient_, if gpu_ and it succeeds.
  bool GpuGaussTransform(double* energy);
};

}  // namespace gmmreg

#endif  // GMMREG_RIGID_COST_FUNCTION_H_
