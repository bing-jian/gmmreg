#ifndef GMMREG_OPTIMIZER_H_
#define GMMREG_OPTIMIZER_H_

#include <vnl/vnl_vector.h>

#include <vector>

namespace gmmreg {

// A function to minimize. The minimizers call f(x) and then gradf(x, g) with
// the same x, so gradf may reuse what f computed.
class CostFunction {
 public:
  virtual ~CostFunction() = default;

  virtual double f(const vnl_vector<double>& x) = 0;
  // g has get_number_of_unknowns() elements.
  virtual void gradf(const vnl_vector<double>& x, vnl_vector<double>& g) = 0;

  int get_number_of_unknowns() const { return number_of_unknowns_; }

 protected:
  void set_number_of_unknowns(int n) { number_of_unknowns_ = n; }

 private:
  int number_of_unknowns_ = 0;
};

// The two minimizers wrap the netlib L-BFGS codes in third_party/lbfgs. They
// replace vnl_lbfgs and vnl_lbfgsb, with the same defaults, and take the same
// steps to the last bit (optimizer_test.cc).
class Minimizer {
 public:
  explicit Minimizer(CostFunction* func) : func_(func) {}
  virtual ~Minimizer() = default;

  // Minimizes from x and leaves the best point found in x. Returns whether it
  // converged.
  virtual bool Minimize(vnl_vector<double>* x) = 0;

  void set_max_function_evals(int n) { max_function_evals_ = n; }
  int num_iterations() const { return num_iterations_; }
  int num_evaluations() const { return num_evaluations_; }

 protected:
  CostFunction* func_;
  int max_function_evals_ = 2000;
  int num_iterations_ = 0;
  int num_evaluations_ = 0;
};

// L-BFGS, for unconstrained problems.
class LbfgsMinimizer : public Minimizer {
 public:
  using Minimizer::Minimizer;
  bool Minimize(vnl_vector<double>* x) override;

  // Whether any call so far stopped at the limit on function evaluations. The
  // only other way not to converge is a failed line search.
  bool reached_max_evals() const { return reached_max_evals_; }

 private:
  bool reached_max_evals_ = false;
};

// L-BFGS-B, for problems with bounds on some of the variables.
class LbfgsbMinimizer : public Minimizer {
 public:
  using Minimizer::Minimizer;
  bool Minimize(vnl_vector<double>* x) override;

  // Keeps variable i within [lower, upper]. The others are unbounded.
  void SetBounds(int i, double lower, double upper);

  // Whether the last call ended with an error, as opposed to converging,
  // reaching the limit on evaluations or finding no better point on the line.
  bool failed() const { return failed_; }

 private:
  void ResizeBounds();

  bool failed_ = false;
  std::vector<long> bound_type_;  // 0: unbounded, 2: both bounds
  std::vector<double> lower_, upper_;
};

}  // namespace gmmreg

#endif  // GMMREG_OPTIMIZER_H_
