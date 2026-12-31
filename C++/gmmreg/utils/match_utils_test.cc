#include "gmmreg/utils/match_utils.h"

#include <gtest/gtest.h>

#include <vector>

namespace gmmreg {
namespace {

// ── ComputeSquaredDistanceMatrix ─────────────────────────────────────────────

// Output size is m×n
TEST(ComputeSquaredDistanceMatrix, OutputSize) {
  PointSet<double> A(3, 2), B(4, 2);
  A.setZero();
  B.setConstant(1);
  PointSet<double> D;
  ComputeSquaredDistanceMatrix(A, B, D);
  EXPECT_EQ(D.rows(), 3);
  EXPECT_EQ(D.cols(), 4);
}

// When A == B the diagonal entries are 0
TEST(ComputeSquaredDistanceMatrix, SelfDistanceIsZero) {
  PointSet<double> A(3, 2);
  A(0, 0) = 1;
  A(0, 1) = 2;
  A(1, 0) = 3;
  A(1, 1) = 4;
  A(2, 0) = 5;
  A(2, 1) = 6;
  PointSet<double> D;
  ComputeSquaredDistanceMatrix(A, A, D);
  for (int i = 0; i < 3; ++i) EXPECT_NEAR(D(i, i), 0.0, 1e-10);
}

// Known values: A=[0,0], B=[3,4] → D[0,0] = 9+16 = 25
TEST(ComputeSquaredDistanceMatrix, KnownValue) {
  PointSet<double> A(1, 2), B(1, 2);
  A(0, 0) = 0;
  A(0, 1) = 0;
  B(0, 0) = 3;
  B(0, 1) = 4;
  PointSet<double> D;
  ComputeSquaredDistanceMatrix(A, B, D);
  EXPECT_NEAR(D(0, 0), 25.0, 1e-10);
}

// D_AB[i,j] == D_BA[j,i] (squared distance is symmetric)
TEST(ComputeSquaredDistanceMatrix, Symmetry) {
  PointSet<double> A(2, 2), B(3, 2);
  A(0, 0) = 0;
  A(0, 1) = 0;
  A(1, 0) = 1;
  A(1, 1) = 1;
  B(0, 0) = 2;
  B(0, 1) = 0;
  B(1, 0) = 0;
  B(1, 1) = 3;
  B(2, 0) = 1;
  B(2, 1) = 2;
  PointSet<double> DAB, DBA;
  ComputeSquaredDistanceMatrix(A, B, DAB);
  ComputeSquaredDistanceMatrix(B, A, DBA);
  for (int i = 0; i < 2; ++i)
    for (int j = 0; j < 3; ++j) EXPECT_NEAR(DAB(i, j), DBA(j, i), 1e-10);
}

// ── SelectPoints ─────────────────────────────────────────────────────────────

// Returns the correct rows and the right count
TEST(SelectPoints, PicksCorrectRows) {
  PointSet<double> pts(4, 2);
  pts(0, 0) = 10;
  pts(0, 1) = 11;
  pts(1, 0) = 20;
  pts(1, 1) = 21;
  pts(2, 0) = 30;
  pts(2, 1) = 31;
  pts(3, 0) = 40;
  pts(3, 1) = 41;
  std::vector<int> idx = {0, 2, 3};
  PointSet<double> sel;
  int n = SelectPoints(pts, idx, sel);
  EXPECT_EQ(n, 3);
  EXPECT_EQ(sel.rows(), 3);
  EXPECT_NEAR(sel(0, 0), 10.0, 1e-10);
  EXPECT_NEAR(sel(1, 0), 30.0, 1e-10);
  EXPECT_NEAR(sel(2, 0), 40.0, 1e-10);
}

// Empty index vector → empty selected, return 0
TEST(SelectPoints, EmptyIndex) {
  PointSet<double> pts(3, 2);
  pts.setConstant(1.0);
  std::vector<int> idx;
  PointSet<double> sel;
  int n = SelectPoints(pts, idx, sel);
  EXPECT_EQ(n, 0);
  EXPECT_EQ(sel.rows(), 0);
}

// ── FindNearestPairs ─────────────────────────────────────────────────────────

// Diagonal-dominant matrix → diagonal pairs selected
TEST(FindNearestPairs, DiagonalMatch) {
  PointSet<double> dist(2, 2);
  dist(0, 0) = 0.1;
  dist(0, 1) = 5.0;
  dist(1, 0) = 5.0;
  dist(1, 1) = 0.1;
  PointSet<int> pairs;
  FindNearestPairs(dist, pairs, 1.0);
  EXPECT_EQ(pairs.cols(), 2);
  // pairs row 0 = row indices, row 1 = col indices
  bool got_00 = (pairs(0, 0) == 0 && pairs(1, 0) == 0);
  bool got_11 = (pairs(0, 1) == 1 && pairs(1, 1) == 1);
  EXPECT_TRUE(got_00);
  EXPECT_TRUE(got_11);
}

// Threshold below all distances → no pairs found
TEST(FindNearestPairs, ThresholdTooLow) {
  PointSet<double> dist(2, 2);
  dist(0, 0) = 1.0;
  dist(0, 1) = 2.0;
  dist(1, 0) = 3.0;
  dist(1, 1) = 4.0;
  PointSet<int> pairs;
  FindNearestPairs(dist, pairs, 0.5);
  EXPECT_EQ(pairs.cols(), 0);
}

// Each column appears at most once in the output
TEST(FindNearestPairs, ColumnSelectedAtMostOnce) {
  // Both rows have their minimum in column 0
  PointSet<double> dist(2, 2);
  dist(0, 0) = 0.1;
  dist(0, 1) = 5.0;
  dist(1, 0) = 0.2;
  dist(1, 1) = 5.0;
  PointSet<int> pairs;
  FindNearestPairs(dist, pairs, 1.0);
  // Row 0 grabs col 0; row 1 cannot grab col 0 again → only 1 pair
  EXPECT_EQ(pairs.cols(), 1);
}

// ── PickIndices ──────────────────────────────────────────────────────────────

// Diagonal-dominant matrix → diagonal indices selected
TEST(PickIndices, DiagonalMatch) {
  PointSet<double> dist(2, 2);
  dist(0, 0) = 0.1;
  dist(0, 1) = 5.0;
  dist(1, 0) = 5.0;
  dist(1, 1) = 0.1;
  std::vector<int> row_idx, col_idx;
  PickIndices(dist, row_idx, col_idx, 1.0);
  EXPECT_EQ(row_idx.size(), 2u);
  EXPECT_EQ(col_idx.size(), 2u);
  EXPECT_EQ(row_idx[0], 0);
  EXPECT_EQ(col_idx[0], 0);
  EXPECT_EQ(row_idx[1], 1);
  EXPECT_EQ(col_idx[1], 1);
}

// Threshold below all values → no indices
TEST(PickIndices, ThresholdTooLow) {
  PointSet<double> dist(2, 2);
  dist.setConstant(1.0);
  std::vector<int> row_idx, col_idx;
  PickIndices(dist, row_idx, col_idx, 0.5);
  EXPECT_TRUE(row_idx.empty());
  EXPECT_TRUE(col_idx.empty());
}

// ── FindWorkingPairs ─────────────────────────────────────────────────────────

// Transformed_M == S → all points pair up (threshold > 0)
TEST(FindWorkingPairs, ExactMatchReturnsAllPairs) {
  PointSet<double> M(3, 2), S(3, 2), transformed_model(3, 2);
  M(0, 0) = 0;
  M(0, 1) = 0;
  M(1, 0) = 1;
  M(1, 1) = 0;
  M(2, 0) = 2;
  M(2, 1) = 0;
  S(0, 0) = 0;
  S(0, 1) = 1;
  S(1, 0) = 1;
  S(1, 1) = 1;
  S(2, 0) = 2;
  S(2, 1) = 1;
  transformed_model = S;  // perfectly aligned
  PointSet<double> working_model, wS;
  int n = FindWorkingPairs(M, S, transformed_model, 0.01, working_model, wS);
  EXPECT_EQ(n, 3);
  EXPECT_EQ(working_model.rows(), 3);
  EXPECT_EQ(wS.rows(), 3);
}

// Transformed_M far from S → no pairs below threshold
TEST(FindWorkingPairs, NoMatchWhenFarApart) {
  PointSet<double> M(2, 2), S(2, 2), transformed_model(2, 2);
  M.setZero();
  S.setZero();
  transformed_model.setConstant(100.0);
  PointSet<double> working_model, wS;
  int n = FindWorkingPairs(M, S, transformed_model, 1.0, working_model, wS);
  EXPECT_EQ(n, 0);
}

}  // namespace
}  // namespace gmmreg
