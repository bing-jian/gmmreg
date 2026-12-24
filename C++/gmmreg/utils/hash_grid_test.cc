#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>

#ifdef _OPENMP
#include <omp.h>
#endif

#include <gtest/gtest.h>
#include <vnl/vnl_matrix.h>

#include "gmmreg/utils/kdtree_gauss_transform.h"
#include "gmmreg/utils/gauss_transform.h"
#include "gmmreg/utils/gauss_terms.h"
#include "gmmreg/utils/grid_kernel.h"
#include "gmmreg/utils/hash_grid.h"

namespace gmmreg {
namespace {

namespace {

// Deterministic pseudo-random points in the unit cube (LCG; no <random> state).
vnl_matrix<double> MakeCloud(int n, int dim, unsigned seed) {
  vnl_matrix<double> pts(n, dim);
  unsigned s = seed;
  for (int i = 0; i < n; ++i)
    for (int d = 0; d < dim; ++d) {
      s = s * 1664525u + 1013904223u;
      pts(i, d) = (s >> 8) / double(1u << 24);
    }
  return pts;
}

double KdCost(const vnl_matrix<double>& moving, const vnl_matrix<double>& fixed,
              double scale, vnl_matrix<double>& grad) {
  NanoflannTree<double> tree(fixed);
  tree.tree.buildIndex();
  return FastGaussTransform(tree, moving, scale, grad);
}

// The grid must find exactly the k-d tree's pairs: cost and gradient agree
// up to summation order.
void ExpectMatchesKdTree(const vnl_matrix<double>& A,
                         const vnl_matrix<double>& B, double scale) {
  HashGrid<double> grid;
  ASSERT_TRUE(grid.Build(B, scale * kDefaultEpsilonCoefficient));
  vnl_matrix<double> g_grid(A.rows(), A.cols()), g_kd(A.rows(), A.cols());
  const double grid_cost = grid.CutoffGaussTransform(A, scale, g_grid);
  const double kd_cost = KdCost(A, B, scale, g_kd);
  EXPECT_NEAR(grid_cost, kd_cost, 1e-12 * std::abs(kd_cost) + 1e-300)
      << "scale=" << scale;
  EXPECT_LE((g_grid - g_kd).absolute_value_max(),
            1e-12 * g_kd.absolute_value_max() + 1e-300)
      << "scale=" << scale;
}

}  // namespace

TEST(HashGrid, MatchesKdTree3D) {
  const vnl_matrix<double> A = MakeCloud(400, 3, 7), B = MakeCloud(350, 3, 11);
  for (double scale : {2.0, 0.5, 0.2, 0.1, 0.05, 0.02}) {
    ExpectMatchesKdTree(A, B, scale);
  }
}

TEST(HashGrid, MatchesKdTree2D) {
  const vnl_matrix<double> A = MakeCloud(400, 2, 3), B = MakeCloud(350, 2, 5);
  for (double scale : {2.0, 0.5, 0.2, 0.1, 0.05, 0.02}) {
    ExpectMatchesKdTree(A, B, scale);
  }
}

// Moving points partly outside the fixed set's bounding box, and clouds of
// different extents, exercise the clamping of the cell range.
TEST(HashGrid, MatchesKdTreeWithOffsetClouds) {
  vnl_matrix<double> A = MakeCloud(300, 3, 21), B = MakeCloud(300, 3, 22);
  A *= 2.0;
  A -= 0.5;
  for (double scale : {0.5, 0.1}) {
    ExpectMatchesKdTree(A, B, scale);
  }
}

// At a tiny cutoff the grid would need far more than 4n + 64 cells, so it
// widens them; the sum must not change.
TEST(HashGrid, WidenedCellsStillMatch) {
  const vnl_matrix<double> A = MakeCloud(200, 3, 31), B = MakeCloud(100, 3, 32);
  const double scale = 1e-3;
  HashGrid<double> grid;
  ASSERT_TRUE(grid.Build(B, scale * kDefaultEpsilonCoefficient));
  EXPECT_GT(grid.cell_size(), 10 * scale * kDefaultEpsilonCoefficient);
  ExpectMatchesKdTree(A, B, scale);
  ExpectMatchesKdTree(B, B, scale);  // self pairs only
}

// Duplicate points and a degenerate (flat) cloud put many points in one cell.
TEST(HashGrid, DuplicateAndFlatPoints) {
  vnl_matrix<double> B = MakeCloud(120, 3, 41);
  for (int i = 0; i < 40; ++i) B.set_row(i, B.get_row(40));
  for (int i = 0; i < 120; ++i) B(i, 2) = 0.25;
  const vnl_matrix<double> A = MakeCloud(150, 3, 42);
  for (double scale : {0.5, 0.05}) {
    ExpectMatchesKdTree(A, B, scale);
  }
}

TEST(HashGrid, MatchesExactWithinEpsilon) {
  const vnl_matrix<double> A = MakeCloud(300, 3, 51), B = MakeCloud(280, 3, 52);
  for (double scale : {0.5, 0.2, 0.05}) {
    HashGrid<double> grid;
    ASSERT_TRUE(grid.Build(B, scale * kDefaultEpsilonCoefficient));
    vnl_matrix<double> g_grid(300, 3), g_exact(300, 3);
    const double grid_cost = grid.CutoffGaussTransform(A, scale, g_grid);
    const double exact = GaussTransform(A, B, scale, g_exact);
    EXPECT_NEAR(grid_cost, exact, kDefaultEpsilon) << "scale=" << scale;
  }
}

// A grid built for a larger cutoff may serve a smaller scale.
TEST(HashGrid, SmallerScaleThanBuiltFor) {
  const vnl_matrix<double> A = MakeCloud(200, 3, 61), B = MakeCloud(200, 3, 62);
  HashGrid<double> grid;
  ASSERT_TRUE(grid.Build(B, 0.5 * kDefaultEpsilonCoefficient));
  vnl_matrix<double> g_grid(200, 3), g_kd(200, 3);
  const double grid_cost = grid.CutoffGaussTransform(A, 0.1, g_grid);
  const double kd_cost = KdCost(A, B, 0.1, g_kd);
  EXPECT_NEAR(grid_cost, kd_cost, 1e-12 * std::abs(kd_cost));
}

TEST(HashGrid, FarAwayQueriesGiveZero) {
  vnl_matrix<double> A = MakeCloud(50, 3, 71);
  const vnl_matrix<double> B = MakeCloud(50, 3, 72);
  A += 100.0;
  HashGrid<double> grid;
  ASSERT_TRUE(grid.Build(B, 0.1 * kDefaultEpsilonCoefficient));
  vnl_matrix<double> g(50, 3, 1.0);
  EXPECT_EQ(grid.CutoffGaussTransform(A, 0.1, g), 0.0);
  EXPECT_EQ(g.absolute_value_max(), 0.0);
}

TEST(HashGrid, NonFiniteQueryContributesNothing) {
  vnl_matrix<double> A = MakeCloud(10, 3, 81);
  const vnl_matrix<double> B = MakeCloud(10, 3, 82);
  A(3, 1) = std::numeric_limits<double>::quiet_NaN();
  A(4, 0) = std::numeric_limits<double>::infinity();
  HashGrid<double> grid;
  ASSERT_TRUE(grid.Build(B, 0.5 * kDefaultEpsilonCoefficient));
  vnl_matrix<double> g(10, 3);
  const double cost = grid.CutoffGaussTransform(A, 0.5, g);
  EXPECT_TRUE(std::isfinite(cost));
  for (int d = 0; d < 3; ++d) {
    EXPECT_EQ(g(3, d), 0.0);
    EXPECT_EQ(g(4, d), 0.0);
  }
}

TEST(HashGrid, EmptySets) {
  const vnl_matrix<double> empty(0, 3), B = MakeCloud(10, 3, 91);
  HashGrid<double> grid;
  ASSERT_TRUE(grid.Build(empty, 0.3));
  EXPECT_EQ(grid.size(), 0);
  vnl_matrix<double> g(10, 3, 1.0);
  EXPECT_EQ(grid.CutoffGaussTransform(B, 0.1, g), 0.0);
  EXPECT_EQ(g.absolute_value_max(), 0.0);

  ASSERT_TRUE(grid.Build(B, 0.3));
  vnl_matrix<double> g0(0, 3);
  EXPECT_EQ(grid.CutoffGaussTransform(empty, 0.1, g0), 0.0);
}

TEST(HashGrid, BuildRejectsBadInput) {
  HashGrid<double> grid;
  EXPECT_FALSE(grid.Build(MakeCloud(10, 1, 1), 0.3));
  EXPECT_FALSE(grid.Build(MakeCloud(10, 4, 1), 0.3));
  EXPECT_FALSE(grid.Build(MakeCloud(10, 3, 1), 0.0));
  EXPECT_FALSE(grid.Build(MakeCloud(10, 3, 1), -1.0));
  EXPECT_FALSE(grid.Build(MakeCloud(10, 3, 1),
                          std::numeric_limits<double>::quiet_NaN()));
  vnl_matrix<double> B = MakeCloud(10, 3, 1);
  B(2, 2) = std::numeric_limits<double>::infinity();
  EXPECT_FALSE(grid.Build(B, 0.3));
  EXPECT_EQ(grid.size(), 0);
  // A grid whose Build failed sums to zero and leaves a zero gradient.
  const vnl_matrix<double> A = MakeCloud(5, 2, 9);
  vnl_matrix<double> g(5, 2, 1.0);
  EXPECT_EQ(grid.CutoffGaussTransform(A, 0.1, g), 0.0);
  EXPECT_EQ(g.absolute_value_max(), 0.0);
}

// Per-row sums added in index order: bit-identical for any thread count.
TEST(HashGrid, CostIndependentOfThreadCount) {
#ifndef _OPENMP
  GTEST_SKIP() << "built without OpenMP";
#else
  const vnl_matrix<double> A = MakeCloud(500, 3, 3), B = MakeCloud(450, 3, 5);
  HashGrid<double> grid;
  ASSERT_TRUE(grid.Build(B, 0.5 * kDefaultEpsilonCoefficient));
  const int saved = omp_get_max_threads();
  omp_set_num_threads(1);
  vnl_matrix<double> g1(500, 3), gn(500, 3);
  const double c1 = grid.CutoffGaussTransform(A, 0.5, g1);
  omp_set_num_threads(8);
  const double cn = grid.CutoffGaussTransform(A, 0.5, gn);
  omp_set_num_threads(saved);
  EXPECT_EQ(c1, cn);
  EXPECT_EQ((g1 - gn).absolute_value_max(), 0.0);
#endif
}

TEST(UseHashGrid, LargeScaleGridSmallScaleKdTree) {
  const vnl_matrix<double> A = MakeCloud(300, 3, 1), B = MakeCloud(300, 3, 2);
  EXPECT_TRUE(UseHashGrid(A, B, 0.5));
  EXPECT_TRUE(UseHashGrid(A, B, 0.1));
  EXPECT_FALSE(UseHashGrid(A, B, 0.01));
}

TEST(UseHashGrid, OnlyTwoOrThreeDimensions) {
  const vnl_matrix<double> A = MakeCloud(50, 4, 1), B = MakeCloud(50, 4, 2);
  EXPECT_FALSE(UseHashGrid(A, B, 10.0));
}

// ── GaussTerms ──────────────────────────────────────────────────────────────

// Through the grid (fraction 0) or the k-d tree (fraction 2), both terms
// must match FastGaussTransform on k-d trees, in 2D and 3D, at a small and a
// large scale, and after Reset for a new scale.
TEST(GaussTerms, MatchesKdTreeBothWays) {
    for (int dim : {2, 3}) {
        const vnl_matrix<double> moving = MakeCloud(400, dim, 11u + dim);
        const vnl_matrix<double> scene = MakeCloud(300, dim, 23u + dim);
        NanoflannTree<double> scene_tree(scene);
        scene_tree.tree.buildIndex();
        for (double fraction : {0.0, 2.0}) {
            GaussTerms<double> terms(fraction);
            for (double scale : {0.03, 0.4}) {
                terms.Reset();
                vnl_matrix<double> g_self(400, dim), g_cross(400, dim);
                vnl_matrix<double> k_self(400, dim), k_cross(400, dim);
                double self = 0, cross = 0;
                terms.Compute(moving, scene_tree, scale, &self, g_self, &cross, g_cross);
                const double want_self = KdCost(moving, moving, scale, k_self);
                const double want_cross = KdCost(moving, scene, scale, k_cross);
                SCOPED_TRACE(::testing::Message() << "dim " << dim << " fraction "
                             << fraction << " scale " << scale);
                EXPECT_NEAR(self, want_self, 1e-12 * want_self);
                EXPECT_NEAR(cross, want_cross, 1e-12 * want_cross);
                EXPECT_LT((g_self - k_self).array_inf_norm(),
                          1e-10 * k_self.array_inf_norm());
                EXPECT_LT((g_cross - k_cross).array_inf_norm(),
                          1e-10 * k_cross.array_inf_norm());
            }
        }
    }
}

// The moving points change between calls at one scale: the self term must
// follow them, while the scene grid is kept.
TEST(GaussTerms, FollowsMovingPointsAtOneScale) {
    const vnl_matrix<double> scene = MakeCloud(300, 3, 5u);
    NanoflannTree<double> scene_tree(scene);
    scene_tree.tree.buildIndex();
    GaussTerms<double> terms(0.0);
    vnl_matrix<double> moving = MakeCloud(200, 3, 7u);
    vnl_matrix<double> g1(200, 3), g2(200, 3), k(200, 3);
    double self = 0, cross = 0;
    terms.Compute(moving, scene_tree, 0.2, &self, g1, &cross, g2);
    moving *= 0.5;
    terms.Compute(moving, scene_tree, 0.2, &self, g1, &cross, g2);
    EXPECT_NEAR(self, KdCost(moving, moving, 0.2, k), 1e-12 * self);
    EXPECT_NEAR(cross, KdCost(moving, scene, 0.2, k), 1e-12 * cross);
}

// ── AVX2 kernel ─────────────────────────────────────────────────────────────

// The kernel's exp must match std::exp to about 1 ulp over the range the
// grid uses (down to -9.2, the cutoff) and beyond, and stay finite and
// non-negative far below it, where the kernel computes terms it discards.
TEST(GridKernel, ExpMatchesStdExp) {
#if defined(GMMREG_HAVE_AVX2_KERNEL)
    if (!SimdGridRunKernel(3)) GTEST_SKIP() << "CPU lacks AVX2 or FMA";
    double worst = 0;
    for (int i = 0; i <= 200000; ++i) {
        const double x = -20.0 * i / 200000.0;
        worst = std::max(worst, std::fabs(ExpNonPositiveAvx2(x) / std::exp(x) - 1));
    }
    EXPECT_LT(worst, 2e-15);
    for (double x : {-87.0, -100.0, -1e4, -1e300}) {
        const double e = ExpNonPositiveAvx2(x);
        EXPECT_GE(e, 0.0) << x;
        EXPECT_LT(e, 2e-38) << x;
    }
#else
    GTEST_SKIP() << "built without the AVX2 kernel";
#endif
}

// With and without the kernel the grid gives the same cost and gradient, up
// to summation order and exp rounding, in 2D and 3D, at scales from a few
// pairs per query to most pairs.
TEST(GridKernel, SimdMatchesScalar) {
    for (int dim : {2, 3}) {
        const vnl_matrix<double> moving = MakeCloud(700, dim, 31u + dim);
        const vnl_matrix<double> fixed = MakeCloud(900, dim, 37u + dim);
        for (double scale : {0.01, 0.05, 0.2, 1.0}) {
            HashGrid<double> simd, scalar;
            scalar.set_use_simd(false);
            ASSERT_TRUE(simd.Build(fixed, scale * kDefaultEpsilonCoefficient));
            ASSERT_TRUE(scalar.Build(fixed, scale * kDefaultEpsilonCoefficient));
            vnl_matrix<double> g_simd(700, dim), g_scalar(700, dim);
            const double e_simd = simd.CutoffGaussTransform(moving, scale, g_simd);
            const double e_scalar = scalar.CutoffGaussTransform(moving, scale, g_scalar);
            SCOPED_TRACE(::testing::Message() << "dim " << dim << " scale " << scale);
            EXPECT_NEAR(e_simd, e_scalar, 1e-13 * e_scalar);
            EXPECT_LT((g_simd - g_scalar).array_inf_norm(),
                      1e-12 * g_scalar.array_inf_norm());
        }
    }
}

// The single-precision kernel's exp, against std::exp at the same float x.
TEST(GridKernel, FloatExpMatchesStdExp) {
#if defined(GMMREG_HAVE_AVX2_KERNEL)
    if (!HaveSimdGridKernels()) GTEST_SKIP() << "CPU lacks AVX2 or FMA";
    double worst = 0;
    for (int i = 0; i <= 200000; ++i) {
        const float x = float(-20.0 * i / 200000.0);
        worst = std::max(worst,
                         std::fabs(ExpNonPositiveAvx2Float(x) / std::exp(double(x)) - 1));
    }
    EXPECT_LT(worst, 2e-7);
    for (float x : {-87.0f, -100.0f, -1e4f, -1e30f}) {
        const float e = ExpNonPositiveAvx2Float(x);
        EXPECT_GE(e, 0.0f) << x;
        EXPECT_LT(e, 2e-38f) << x;
    }
#else
    GTEST_SKIP() << "built without the AVX2 kernel";
#endif
}

// Single precision against double: relative errors measured below 3e-8 in
// the cost and 3e-7 in the gradient; checked at 1e-6 and 1e-5. The clouds
// are also moved far from the origin: the float copy is relative to the
// grid's corner, so precision must not depend on the offset. The result
// must differ from the double one, which shows the float kernel ran, and
// must not depend on the thread count.
TEST(GridKernel, SinglePrecisionMatchesDouble) {
    if (!HaveSimdGridKernels()) GTEST_SKIP() << "no AVX2 kernel here";
    for (int dim : {2, 3}) {
        for (double offset : {0.0, 1000.0}) {
            vnl_matrix<double> moving = MakeCloud(700, dim, 41u + dim);
            vnl_matrix<double> fixed = MakeCloud(900, dim, 43u + dim);
            moving += offset;
            fixed += offset;
            for (double scale : {0.01, 0.05, 0.2, 1.0}) {
                HashGrid<double> single, dbl;
                single.set_single_precision(true);
                ASSERT_TRUE(single.Build(fixed, scale * kDefaultEpsilonCoefficient));
                ASSERT_TRUE(dbl.Build(fixed, scale * kDefaultEpsilonCoefficient));
                vnl_matrix<double> g_single(700, dim), g_dbl(700, dim), g_one(700, dim);
                const double e_single = single.CutoffGaussTransform(moving, scale, g_single);
                const double e_dbl = dbl.CutoffGaussTransform(moving, scale, g_dbl);
                SCOPED_TRACE(::testing::Message() << "dim " << dim << " offset " << offset
                             << " scale " << scale);
                EXPECT_NEAR(e_single, e_dbl, 1e-6 * e_dbl);
                EXPECT_LT((g_single - g_dbl).array_inf_norm(),
                          1e-5 * g_dbl.array_inf_norm());
                EXPECT_NE(e_single, e_dbl);
#ifdef _OPENMP
                const int saved = omp_get_max_threads();
                omp_set_num_threads(1);
                const double e_one = single.CutoffGaussTransform(moving, scale, g_one);
                omp_set_num_threads(saved);
                EXPECT_EQ(e_one, e_single);
                EXPECT_EQ((g_one - g_single).absolute_value_max(), 0.0);
#endif
            }
        }
    }
}

// The flag takes effect at Build and survives it; off again, the grid gives
// the double result exactly.
TEST(GridKernel, SinglePrecisionTakesEffectAtBuild) {
    if (!HaveSimdGridKernels()) GTEST_SKIP() << "no AVX2 kernel here";
    const vnl_matrix<double> moving = MakeCloud(300, 3, 51u);
    const vnl_matrix<double> fixed = MakeCloud(300, 3, 53u);
    const double scale = 0.2, cutoff = scale * kDefaultEpsilonCoefficient;
    vnl_matrix<double> g(300, 3);
    HashGrid<double> dbl;
    ASSERT_TRUE(dbl.Build(fixed, cutoff));
    const double e_dbl = dbl.CutoffGaussTransform(moving, scale, g);

    HashGrid<double> grid;
    ASSERT_TRUE(grid.Build(fixed, cutoff));
    grid.set_single_precision(true);  // not yet built with it
    EXPECT_EQ(grid.CutoffGaussTransform(moving, scale, g), e_dbl);
    ASSERT_TRUE(grid.Build(fixed, cutoff));
    const double e_single = grid.CutoffGaussTransform(moving, scale, g);
    EXPECT_NE(e_single, e_dbl);
    ASSERT_TRUE(grid.Build(fixed, cutoff));  // the flag survives Build
    EXPECT_EQ(grid.CutoffGaussTransform(moving, scale, g), e_single);
    grid.set_single_precision(false);
    ASSERT_TRUE(grid.Build(fixed, cutoff));
    EXPECT_EQ(grid.CutoffGaussTransform(moving, scale, g), e_dbl);
}

// GaussTerms passes the flag to both of its grids.
TEST(GaussTerms, SinglePrecisionMatchesKdTree) {
    if (!HaveSimdGridKernels()) GTEST_SKIP() << "no AVX2 kernel here";
    const vnl_matrix<double> moving = MakeCloud(400, 3, 61u);
    const vnl_matrix<double> scene = MakeCloud(300, 3, 63u);
    NanoflannTree<double> scene_tree(scene);
    scene_tree.tree.buildIndex();
    GaussTerms<double> terms(0.0), dbl_terms(0.0);
    terms.set_single_precision(true);
    const double scale = 0.4;
    vnl_matrix<double> g_self(400, 3), g_cross(400, 3), k(400, 3);
    double self = 0, cross = 0, dbl_self = 0, dbl_cross = 0;
    terms.Compute(moving, scene_tree, scale, &self, g_self, &cross, g_cross);
    dbl_terms.Compute(moving, scene_tree, scale, &dbl_self, g_self, &dbl_cross, g_cross);
    EXPECT_NEAR(self, KdCost(moving, moving, scale, k), 1e-6 * self);
    EXPECT_NEAR(cross, KdCost(moving, scene, scale, k), 1e-6 * cross);
    EXPECT_NE(self, dbl_self);
    EXPECT_NE(cross, dbl_cross);
}

}  // namespace
}  // namespace gmmreg
