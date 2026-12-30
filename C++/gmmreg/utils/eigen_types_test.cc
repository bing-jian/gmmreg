#include "gmmreg/utils/eigen_types.h"

#include <gtest/gtest.h>
#include <vnl/vnl_matrix.h>

#include "gmmreg/utils/vnl_eigen.h"

namespace gmmreg {
namespace {

// The build defines EIGEN_DONT_PARALLELIZE, so Eigen never splits a product
// across threads (its results would then depend on OMP_NUM_THREADS).
TEST(EigenTypes, EigenRunsSingleThreaded) {
#ifndef EIGEN_DONT_PARALLELIZE
  FAIL() << "EIGEN_DONT_PARALLELIZE is not defined";
#endif
  EXPECT_EQ(Eigen::nbThreads(), 1);
}

TEST(VnlEigen, AsEigenViewsVnlStorage) {
  vnl_matrix<double> m(3, 2);
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 2; ++j) m(i, j) = 10 * i + j;
  auto view = AsEigen(m);
  EXPECT_EQ(view.data(), m.data_block());
  EXPECT_EQ(view(2, 1), 21.0);
  view(1, 0) = -1;
  EXPECT_EQ(m(1, 0), -1.0);
  const vnl_matrix<double>& cm = m;
  EXPECT_EQ(AsEigen(cm)(0, 1), 1.0);
}

TEST(VnlEigen, CopyToVnlResizesAndCopies) {
  DenseMatrix<double> e(2, 3);
  e << 1, 2, 3, 4, 5, 6;
  vnl_matrix<double> v;
  CopyToVnl(e, v);
  ASSERT_EQ(v.rows(), 2u);
  ASSERT_EQ(v.cols(), 3u);
  EXPECT_EQ(v(1, 2), 6.0);
  EXPECT_EQ(v(0, 1), 2.0);
}

TEST(VnlEigen, EmptyMatrices) {
  vnl_matrix<double> v;
  EXPECT_EQ(AsEigen(v).size(), 0);
  vnl_matrix<double> out(4, 4);
  CopyToVnl(DenseMatrix<double>(0, 3), out);
  EXPECT_EQ(out.rows(), 0u);
  EXPECT_EQ(out.cols(), 3u);
}

TEST(ContiguousRows, ViewsRowMajorStorageWithoutCopying) {
  PointSet<double> p(4, 3);
  p.setRandom();
  ContiguousRows<PointSet<double>> rows(p);
  EXPECT_EQ(rows.data(), p.data());
  EXPECT_FALSE(rows.copied());

  // Whole rows of a row-major matrix are still contiguous.
  auto top = p.topRows(2);
  ContiguousRows<decltype(top)> top_rows(top);
  EXPECT_EQ(top_rows.data(), p.data());
  EXPECT_EQ(top_rows.rows(), 2);
}

TEST(ContiguousRows, CopiesOtherLayouts) {
  DenseMatrix<double> c(4, 3);
  c.setRandom();
  ContiguousRows<DenseMatrix<double>> rows(c);
  EXPECT_TRUE(rows.copied());
  for (int i = 0; i < 4; ++i)
    for (int j = 0; j < 3; ++j) EXPECT_EQ(rows.data()[i * 3 + j], c(i, j));

  PointSet<double> wide(4, 5);
  wide.setRandom();
  auto left = wide.leftCols(3);
  ContiguousRows<decltype(left)> left_rows(left);
  EXPECT_TRUE(left_rows.copied());
  EXPECT_EQ(left_rows.data()[1 * 3 + 2], wide(1, 2));

  // An expression is evaluated into the copy.
  PointSet<double> twice = 2 * wide;
  auto expr = 2 * wide;
  ContiguousRows<decltype(expr)> expr_rows(expr);
  EXPECT_TRUE(expr_rows.copied());
  EXPECT_EQ(expr_rows.data()[7], twice.data()[7]);
}

TEST(AsPointSet, ViewsParametersAsRows) {
  Vector<double> v(6);
  v << 1, 2, 3, 4, 5, 6;
  const Vector<double>& cv = v;
  EXPECT_EQ(AsPointSet(cv, 2).rows(), 3);
  EXPECT_EQ(AsPointSet(cv, 2)(1, 0), 3);
  AsPointSet(v, 3)(1, 2) = 60;  // writes through
  EXPECT_EQ(v[5], 60);
}

}  // namespace
}  // namespace gmmreg
