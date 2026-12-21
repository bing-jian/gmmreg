#ifndef GMMREG_UTILS_EM_UTILS_H_
#define GMMREG_UTILS_EM_UTILS_H_

#include <vnl/vnl_matrix.h>
#include <vnl/vnl_vector.h>

namespace gmmreg {

// The E step of the EM methods: P(i, j) is the posterior probability that
// scene point y_j came from model point x_i (each column sums to 1, or to
// less with the outlier term), and E = -sum_j log(column sum before
// normalizing). If some column sum is below 1e-12, P is all zeros and E is
// left unchanged.
template <typename T>
void ComputeP(const vnl_matrix<T>& x, const vnl_matrix<T>& y, vnl_matrix<T>& P,
              T& E, T sigma, int outliers);

// What the M step needs from P, without storing the m x s matrix:
// p1[i] = sum_j P(i, j) and py = P * y (m x d), with E as in ComputeP.
// Two passes over the Gaussian terms (column sums, then the sums over each
// row), parallel over columns and rows respectively, so memory is O(m + s)
// and the result does not depend on the thread count. Returns false, with
// p1 and py zero and E unchanged, where ComputeP would zero P.
template <typename T>
bool ComputePStats(const vnl_matrix<T>& x, const vnl_matrix<T>& y, T sigma, int outliers,
                   vnl_vector<T>* p1, vnl_matrix<T>* py, T* E);

}  // namespace gmmreg

#include "em_utils.cc"

#endif // GMMREG_UTILS_EM_UTILS_H_
