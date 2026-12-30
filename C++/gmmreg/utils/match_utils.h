#ifndef GMMREG_UTILS_MATCH_UTILS_H_
#define GMMREG_UTILS_MATCH_UTILS_H_

#include <vector>

#include "gmmreg/utils/eigen_types.h"

namespace gmmreg {

template <typename T>
void ComputeSquaredDistanceMatrix(const PointSet<T>& A, const PointSet<T>& B, PointSet<T>& D);

template <typename T>
int SelectPoints(const PointSet<T>& pts, const std::vector<int>& index, PointSet<T>& selected);

template <typename T>
void PickIndices(const PointSet<T>& dist, std::vector<int>& row_index, std::vector<int>& col_index,
                 const T& threshold);

template <typename T>
void FindNearestPairs(const PointSet<T>& dist, PointSet<int>& pairs, const T& threshold);

template <typename T>
int FindWorkingPairs(const PointSet<T>& M, const PointSet<T>& S,
                     const PointSet<T>& transformed_model, const T& threshold,
                     PointSet<T>& working_model, PointSet<T>& working_scene);

template <typename T>
void ComputeSquaredDistanceMatrix(const PointSet<T>& A, const PointSet<T>& B, PointSet<T>& D) {
  int m = A.rows();
  int n = B.rows();
  // asssert(A.cols()==B.cols());
  D.resize(m, n);

#pragma omp for
  for (int i = 0; i < m; ++i) {
    for (int j = 0; j < n; ++j) {
      D(i, j) = (A.row(i) - B.row(j)).squaredNorm();
    }
  }
}

template <typename T>
int SelectPoints(const PointSet<T>& pts, const std::vector<int>& index, PointSet<T>& selected) {
  int n = index.size();
  int d = pts.cols();
  selected.resize(n, d);
  for (int i = 0; i < n; ++i) {
    selected.row(i) = pts.row(index[i]);
  }
  return n;
}

template <typename T>
void FindNearestPairs(const PointSet<T>& dist, PointSet<int>& pairs, const T& threshold) {
  int m = dist.rows();
  int n = dist.cols();
  std::vector<int> col_selected(n, 0);
  std::vector<int> row_index, col_index;
  for (int i = 0; i < m; ++i) {
    T min_dist = dist.row(i).minCoeff();
    if (min_dist < threshold) {
      for (int j = 0; j < n; ++j) {
        if (dist(i, j) == min_dist && col_selected[j] == 0) {
          row_index.push_back(i);
          col_index.push_back(j);
          col_selected[j] = 1;
        }
      }
    }
  }
  pairs.resize(2, row_index.size());
  for (int i = 0; i < pairs.cols(); ++i) {
    pairs(0, i) = row_index[i];
    pairs(1, i) = col_index[i];
  }
}

template <typename T>
void PickIndices(const PointSet<T>& dist, std::vector<int>& row_index, std::vector<int>& col_index,
                 const T& threshold) {
  int m = dist.rows();
  int n = dist.cols();
  std::vector<int> col_flag(n, 0);
  for (int i = 0; i < m; ++i) {
    T min_dist = dist.row(i).minCoeff();
    if (min_dist < threshold) {
      for (int j = 0; j < n; ++j) {
        if (dist(i, j) == min_dist && col_flag[j] == 0) {
          row_index.push_back(i);
          col_index.push_back(j);
          col_flag[j] = 1;
        }
      }
    }
  }
}

template <typename T>
int FindWorkingPairs(const PointSet<T>& M, const PointSet<T>& S,
                     const PointSet<T>& transformed_model, const T& threshold,
                     PointSet<T>& working_model, PointSet<T>& working_scene) {
  PointSet<T> dist;
  ComputeSquaredDistanceMatrix<T>(transformed_model, S, dist);
  std::vector<int> row_index, col_index;
  PickIndices<T>(dist, row_index, col_index, threshold);
  SelectPoints<T>(M, row_index, working_model);
  SelectPoints<T>(S, col_index, working_scene);
  return row_index.size();
}

}  // namespace gmmreg

#endif  // GMMREG_UTILS_MATCH_UTILS_H_
