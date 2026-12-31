#include "gmmreg/optimizer.h"

#include <cstring>
#include <iostream>

#include "third_party/lbfgs/v3p_netlib.h"

namespace gmmreg {

namespace {

// Number of past steps the approximate Hessian is built from.
constexpr long kMemory = 5;
// Stop when the (projected) gradient is this small.
constexpr double kGradientTolerance = 1e-5;

bool StartsWith(const char* text, const char* prefix) {
  return std::strncmp(text, prefix, std::strlen(prefix)) == 0;
}

}  // namespace

bool LbfgsMinimizer::Minimize(vnl_vector<double>* x) {
  long n = func_->get_number_of_unknowns();
  long m = kMemory;

  v3p_netlib_lbfgs_global_t state;  // must persist through the calls below
  v3p_netlib_lbfgs_init(&state);
  long iprint[2] = {-1, 0};  // no output
  long diagco = 0;           // no initial Hessian diagonal is given
  double eps = kGradientTolerance;
  double xtol = 1e-16;
  long iflag = 0;

  vnl_vector<double> g(n), diag(n), w(n * (2 * m + 1) + 2 * m);
  vnl_vector<double> best_x;
  double best_f = 0;
  num_evaluations_ = 0;
  num_iterations_ = 0;
  while (true) {
    double f = func_->f(*x);
    func_->gradf(*x, g);
    if (num_evaluations_ == 0 || f < best_f) {
      best_x = *x;
      best_f = f;
    }
    v3p_netlib_lbfgs_(&n, &m, x->data_block(), &f, g.data_block(), &diagco, diag.data_block(),
                      iprint, &eps, &xtol, w.data_block(), &iflag, &state);
    ++num_evaluations_;
    ++num_iterations_;  // like vnl_lbfgs, counts evaluations
    if (iflag == 0) {
      *x = best_x;
      return true;
    }
    if (iflag < 0) {
      std::cerr << "L-BFGS failed: "
                << (iflag == -1 ? "no better point on the search line" : "invalid input")
                << std::endl;
      *x = best_x;
      return false;
    }
    if (num_evaluations_ > max_function_evals_) {
      reached_max_evals_ = true;
      *x = best_x;
      return false;
    }
  }
}

void LbfgsbMinimizer::ResizeBounds() {
  const int n = func_->get_number_of_unknowns();
  bound_type_.resize(n, 0);
  lower_.resize(n, 0.0);
  upper_.resize(n, 0.0);
}

void LbfgsbMinimizer::SetBounds(int i, double lower, double upper) {
  ResizeBounds();
  bound_type_[i] = 2;
  lower_[i] = lower;
  upper_[i] = upper;
}

bool LbfgsbMinimizer::Minimize(vnl_vector<double>* x) {
  ResizeBounds();
  const long n = func_->get_number_of_unknowns();
  const long m = kMemory;
  const double factr = 1e7;  // stop when f changes by less than this times 2.2e-16
  const double pgtol = kGradientTolerance;
  const long iprint = -1;  // no output

  double f = 0;
  vnl_vector<double> g(n);
  std::vector<double> wa(2 * m * n + 11 * m * m + 5 * n + 8 * m);
  std::vector<long> iwa(3 * n);
  char task[61] = "START                                                       ";
  char csave[60] = {};
  long lsave[4] = {}, isave[44] = {};
  double dsave[29] = {};

  vnl_vector<double> best_x(*x);
  double best_f = 0;
  num_evaluations_ = 0;
  num_iterations_ = 0;
  failed_ = false;
  bool converged = false;
  while (true) {
    v3p_netlib_setulb_(&n, &m, x->data_block(), lower_.data(), upper_.data(), bound_type_.data(),
                       &f, g.data_block(), &factr, &pgtol, wa.data(), iwa.data(), task, &iprint,
                       csave, lsave, isave, dsave);
    if (StartsWith(task, "FG")) {
      f = func_->f(*x);
      func_->gradf(*x, g);
      if (num_evaluations_ == 0 || f < best_f) {
        best_x = *x;
        best_f = f;
      }
      ++num_evaluations_;
    } else if (StartsWith(task, "NEW_X")) {
      ++num_iterations_;
    } else if (StartsWith(task, "CONVERGENCE")) {
      if (f < best_f) best_x = *x;
      converged = true;
      break;
    } else {
      failed_ = !StartsWith(task, "ABNORMAL_TERMINATION_IN_LNSRCH");
      break;
    }
    if (num_evaluations_ > max_function_evals_) break;
  }
  *x = best_x;
  return converged;
}

}  // namespace gmmreg
