#ifndef GMMREG_UTILS_EM_UTILS_H_
#define GMMREG_UTILS_EM_UTILS_H_

#include <vnl/vnl_matrix.h>
#include <vnl/vnl_vector.h>

#include <algorithm>
#include <cmath>
#include <vector>

namespace gmmreg {

// The E step of the EM methods: P(i, j) is the posterior probability that
// scene point y_j came from model point x_i (each column sums to 1, or to
// less with the outlier term), and E = -sum_j log(column sum before
// normalizing). If some column sum is below 1e-12, P is all zeros and E is
// left unchanged.
template <typename T>
void ComputeP(const vnl_matrix<T>& x, const vnl_matrix<T>& y, vnl_matrix<T>& P, T& E, T sigma,
              int outliers);

// What the M step needs from P, without storing the m x s matrix:
// p1[i] = sum_j P(i, j) and py = P * y (m x d), with E as in ComputeP.
// Two passes over the Gaussian terms (column sums, then the sums over each
// row), parallel over columns and rows respectively, so memory is O(m + s)
// and the result does not depend on the thread count. Returns false, with
// p1 and py zero and E unchanged, where ComputeP would zero P.
template <typename T>
bool ComputePStats(const vnl_matrix<T>& x, const vnl_matrix<T>& y, T sigma, int outliers,
                   vnl_vector<T>* p1, vnl_matrix<T>* py, T* E);

template <typename T>
void ComputeP(const vnl_matrix<T>& x, const vnl_matrix<T>& y, vnl_matrix<T>& P, T& E, T sigma,
              int outliers) {
  T k;
  k = -2 * sigma * sigma;

  vnl_vector<T> column_sum;
  int m = x.rows();
  int s = y.rows();
  int d = x.cols();
  column_sum.set_size(s);
  column_sum.fill(0);
  T outlier_term = outliers * pow((2 * sigma * sigma * 3.1415926), 0.5 * d);
#pragma omp for
  for (int i = 0; i < m; ++i) {
    for (int j = 0; j < s; ++j) {
      T r = 0;
      for (int t = 0; t < d; ++t) {
        r += (x(i, t) - y(j, t)) * (x(i, t) - y(j, t));
      }
      P(i, j) = exp(r / k);
      column_sum[j] += P(i, j);
    }
  }

  if (outliers != 0) {
#pragma omp for
    for (int i = 0; i < s; ++i) column_sum[i] += outlier_term;
  }
  if (column_sum.min_value() > (1e-12)) {
    E = 0;
#pragma omp for
    for (int i = 0; i < s; ++i) {
      for (int j = 0; j < m; ++j) {
        P(j, i) = P(j, i) / column_sum[i];
      }
      E -= log(column_sum[i]);
    }
  } else {
    P.fill(0);
  }
}

template <typename T>
bool ComputePStats(const vnl_matrix<T>& x, const vnl_matrix<T>& y, T sigma, int outliers,
                   vnl_vector<T>* p1, vnl_matrix<T>* py, T* E) {
  const int m = x.rows(), s = y.rows(), d = x.cols();
  const T k = -2 * sigma * sigma;
  const T outlier_term = outliers * pow((2 * sigma * sigma * 3.1415926), 0.5 * d);
  const T* X = x.data_block();
  const T* Y = y.data_block();
  p1->set_size(m);
  p1->fill(0);
  py->set_size(m, d);
  py->fill(0);

  // Pass 1: column sums, each column summed in row order by one thread.
  std::vector<T> column_sum(s);
#pragma omp parallel for
  for (int j = 0; j < s; ++j) {
    T sum = 0;
    for (int i = 0; i < m; ++i) {
      T r = 0;
      for (int t = 0; t < d; ++t) {
        const T diff = X[i * d + t] - Y[j * d + t];
        r += diff * diff;
      }
      sum += exp(r / k);
    }
    column_sum[j] = sum + (outliers != 0 ? outlier_term : T(0));
  }
  T min_sum = column_sum.empty() ? T(1) : column_sum[0];
  for (int j = 0; j < s; ++j) min_sum = std::min(min_sum, column_sum[j]);
  if (!(min_sum > T(1e-12))) return false;

  // Pass 2: each row's sums, in column order, by one thread.
  T* P1 = p1->data_block();
  T* PY = py->data_block();
#pragma omp parallel for
  for (int i = 0; i < m; ++i) {
    for (int j = 0; j < s; ++j) {
      T r = 0;
      for (int t = 0; t < d; ++t) {
        const T diff = X[i * d + t] - Y[j * d + t];
        r += diff * diff;
      }
      const T p = exp(r / k) / column_sum[j];
      P1[i] += p;
      for (int t = 0; t < d; ++t) PY[i * d + t] += p * Y[j * d + t];
    }
  }
  T e = 0;
  for (int j = 0; j < s; ++j) e -= log(column_sum[j]);
  *E = e;
  return true;
}

}  // namespace gmmreg

#endif  // GMMREG_UTILS_EM_UTILS_H_
