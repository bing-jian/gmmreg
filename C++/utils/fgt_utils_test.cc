#include <memory>

#ifdef _OPENMP
#include <omp.h>
#endif

#include <gtest/gtest.h>
#include <vnl/vnl_matrix.h>

#include "fgt_utils.h"
#include "gauss_transform.h"

using namespace gmmreg;

template <typename T>
std::unique_ptr<NanoflannTree<T>> MakeTree(const vnl_matrix<T>& pts) {
    auto tree = std::make_unique<NanoflannTree<T>>(pts);
    tree->tree.buildIndex();
    return tree;
}

// ── NanoflannTree ────────────────────────────────────────────────────────────

TEST(NanoflannTree, PointCount) {
    vnl_matrix<double> pts(5, 3);
    pts.fill(0.0);
    auto tree = MakeTree(pts);
    EXPECT_EQ(tree->matrix_adaptor.kdtree_get_point_count(), 5u);
}

// ── FastGaussTransform ───────────────────────────────────────────────────────

// Single identical point: all neighbors found, result ≈ 1.0
TEST(FastGaussTransform, IdenticalSinglePoint) {
    vnl_matrix<double> A(1, 2), B(1, 2);
    A(0, 0) = 1.0; A(0, 1) = 2.0;
    B = A;
    auto tree = MakeTree(B);
    vnl_matrix<double> grad(1, 2, 0.0);
    EXPECT_NEAR(FastGaussTransform(*tree, A, 1.0, grad), 1.0, 1e-4);
}

// Large scale captures all neighbors: FGT should closely match exact
TEST(FastGaussTransform, MatchesExactForLargeScale) {
    vnl_matrix<double> A(4, 2), B(4, 2);
    A(0,0)=0.1; A(0,1)=0.2;  A(1,0)=0.5; A(1,1)=0.3;
    A(2,0)=0.8; A(2,1)=0.7;  A(3,0)=0.3; A(3,1)=0.9;
    B(0,0)=0.2; B(0,1)=0.4;  B(1,0)=0.6; B(1,1)=0.1;
    B(2,0)=0.3; B(2,1)=0.8;  B(3,0)=0.7; B(3,1)=0.5;
    double scale = 5.0;

    auto tree = MakeTree(B);
    vnl_matrix<double> fast_grad(4, 2, 0.0), exact_grad(4, 2, 0.0);
    double fast  = FastGaussTransform(*tree, A, scale, fast_grad);
    double exact = GaussTransform(A, B, scale, exact_grad);

    EXPECT_NEAR(fast, exact, 1e-3);
    for (int i = 0; i < 4; ++i)
        for (int d = 0; d < 2; ++d)
            EXPECT_NEAR(fast_grad(i, d), exact_grad(i, d), 1e-3)
                << "Gradient mismatch at (" << i << ", " << d << ")";
}

// Result is always in (0, 1]
TEST(FastGaussTransform, ResultInRange) {
    vnl_matrix<double> A(3, 2), B(3, 2);
    A(0,0)=0.1; A(0,1)=0.2;  A(1,0)=0.5; A(1,1)=0.3;  A(2,0)=0.8; A(2,1)=0.7;
    B(0,0)=0.2; B(0,1)=0.4;  B(1,0)=0.6; B(1,1)=0.1;  B(2,0)=0.3; B(2,1)=0.8;
    auto tree = MakeTree(B);
    vnl_matrix<double> grad(3, 2, 0.0);
    double result = FastGaussTransform(*tree, A, 0.5, grad);
    EXPECT_GT(result, 0.0);
    EXPECT_LE(result, 1.0);
}

// Gradient matches central finite differences (large scale minimises cutoff effects)
TEST(FastGaussTransform, GradientNumericalCheck) {
    vnl_matrix<double> A(3, 2), B(4, 2);
    A(0,0)=0.1; A(0,1)=0.2;  A(1,0)=0.5; A(1,1)=0.3;  A(2,0)=0.8; A(2,1)=0.7;
    B(0,0)=0.2; B(0,1)=0.4;  B(1,0)=0.6; B(1,1)=0.1;
    B(2,0)=0.3; B(2,1)=0.9;  B(3,0)=0.7; B(3,1)=0.5;
    double scale = 5.0;

    auto tree = MakeTree(B);
    vnl_matrix<double> grad(3, 2, 0.0);
    FastGaussTransform(*tree, A, scale, grad);

    const double eps = 1e-5;
    for (int i = 0; i < 3; ++i) {
        for (int d = 0; d < 2; ++d) {
            vnl_matrix<double> A_plus = A, A_minus = A;
            A_plus(i, d) += eps;
            A_minus(i, d) -= eps;
            vnl_matrix<double> g(3, 2, 0.0);
            double fp = FastGaussTransform(*tree, A_plus, scale, g);
            g.fill(0.0);
            double fm = FastGaussTransform(*tree, A_minus, scale, g);
            double fd = (fp - fm) / (2.0 * eps);
            EXPECT_NEAR(grad(i, d), fd, 1e-4)
                << "Gradient mismatch at (" << i << ", " << d << ")";
        }
    }
}

// ── Exact vs kd-tree switch ──────────────────────────────────────────────────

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

TEST(EstimatePairFractionWithinCutoff, LargeScaleIsOne) {
    vnl_matrix<double> A = MakeCloud(50, 3, 1), B = MakeCloud(40, 3, 2);
    EXPECT_DOUBLE_EQ(EstimatePairFractionWithinCutoff(A, B, 10.0), 1.0);
}

TEST(EstimatePairFractionWithinCutoff, DistantSetsIsZero) {
    vnl_matrix<double> A = MakeCloud(50, 3, 1), B = MakeCloud(40, 3, 2);
    B += 100.0;
    EXPECT_DOUBLE_EQ(EstimatePairFractionWithinCutoff(A, B, 0.1), 0.0);
}

TEST(EstimatePairFractionWithinCutoff, EmptyInputIsZero) {
    vnl_matrix<double> A(0, 3), B = MakeCloud(10, 3, 2);
    EXPECT_DOUBLE_EQ(EstimatePairFractionWithinCutoff(A, B, 1.0), 0.0);
}

TEST(EstimatePairFractionWithinCutoff, DecreasesWithScale) {
    vnl_matrix<double> A = MakeCloud(300, 3, 1), B = MakeCloud(300, 3, 2);
    double prev = 1.0;
    for (double scale : {0.5, 0.2, 0.1, 0.05}) {
        double f = EstimatePairFractionWithinCutoff(A, B, scale);
        EXPECT_LE(f, prev) << "scale=" << scale;
        prev = f;
    }
}

TEST(UseExactGaussTransform, LargeScaleExactSmallScaleKdTree) {
    vnl_matrix<double> A = MakeCloud(300, 3, 1), B = MakeCloud(300, 3, 2);
    EXPECT_TRUE(UseExactGaussTransform(A, B, 0.5));
    EXPECT_FALSE(UseExactGaussTransform(A, B, 0.02));
}

// Both sums must give the same cost whichever the switch picks: each pair the
// kd-tree drops contributes less than DEFAULT_EPSILON, so the averaged costs
// differ by at most DEFAULT_EPSILON.
TEST(UseExactGaussTransform, ExactAndKdTreeGiveSameCost) {
    vnl_matrix<double> A = MakeCloud(400, 3, 7), B = MakeCloud(350, 3, 11);
    auto tree = MakeTree(B);
    for (double scale : {0.5, 0.2, 0.1, 0.05, 0.02}) {
        vnl_matrix<double> g_exact(400, 3, 0.0), g_kd(400, 3, 0.0);
        double exact = GaussTransform(A, B, scale, g_exact);
        double kd = FastGaussTransform(*tree, A, scale, g_kd);
        EXPECT_NEAR(exact, kd, DEFAULT_EPSILON) << "scale=" << scale;
        EXPECT_LT((g_exact - g_kd).absolute_value_max(),
                  1e-2 * g_exact.absolute_value_max() + 1e-12)
            << "scale=" << scale;
    }
}

// The cost must not depend on the number of OpenMP threads: summing with an
// OpenMP reduction adds per-thread partial sums in arbitrary order, and the
// rounding differences were amplified by L-BFGS into a flaky TPS regression
// test (TpsL2FishTest). Both sums must be bit-identical for 1 and many threads.
TEST(GaussTransform, CostIndependentOfThreadCount) {
#ifndef _OPENMP
    GTEST_SKIP() << "built without OpenMP";
#else
    vnl_matrix<double> A = MakeCloud(500, 3, 3), B = MakeCloud(450, 3, 5);
    auto tree = MakeTree(B);
    const int saved = omp_get_max_threads();
    for (double scale : {0.5, 0.05}) {
        omp_set_num_threads(1);
        vnl_matrix<double> g1(500, 3, 0.0), gk1(500, 3, 0.0);
        const double exact1 = GaussTransform(A, B, scale, g1);
        const double kd1 = FastGaussTransform(*tree, A, scale, gk1);
        for (int threads : {2, 3, 8}) {
            omp_set_num_threads(threads);
            for (int rep = 0; rep < 3; ++rep) {
                vnl_matrix<double> g(500, 3, 0.0), gk(500, 3, 0.0);
                EXPECT_EQ(GaussTransform(A, B, scale, g), exact1)
                    << "exact, scale=" << scale << " threads=" << threads;
                EXPECT_EQ(FastGaussTransform(*tree, A, scale, gk), kd1)
                    << "kd-tree, scale=" << scale << " threads=" << threads;
                EXPECT_EQ((g - g1).absolute_value_max(), 0.0);
                EXPECT_EQ((gk - gk1).absolute_value_max(), 0.0);
            }
        }
    }
    omp_set_num_threads(saved);
#endif
}

// ── FastNeighborSearch ───────────────────────────────────────────────────────

// Large scale: every point finds all others, yielding m*m edges
TEST(FastNeighborSearch, LargeScaleAllPairsFound) {
    vnl_matrix<double> A(3, 2);
    A(0,0)=0.0; A(0,1)=0.0;
    A(1,0)=0.1; A(1,1)=0.1;
    A(2,0)=0.2; A(2,1)=0.2;
    auto tree = MakeTree(A);
    std::vector<std::pair<int, int>> edges;
    ASSERT_TRUE(FastNeighborSearch(*tree, A, 100.0, &edges));
    EXPECT_EQ(edges.size(), 9u);
}

// Tiny scale with distant points: only self-pairs (dist=0) are within radius
TEST(FastNeighborSearch, SmallScaleOnlySelfEdges) {
    vnl_matrix<double> A(2, 2);
    A(0,0)=0.0;   A(0,1)=0.0;
    A(1,0)=100.0; A(1,1)=100.0;
    auto tree = MakeTree(A);
    std::vector<std::pair<int, int>> edges;
    ASSERT_TRUE(FastNeighborSearch(*tree, A, 0.001, &edges));
    for (const auto& e : edges)
        EXPECT_EQ(e.first, e.second) << "Non-self edge found with tiny scale";
}

// A tree built on other points must be refused, not silently filtered: its
// indices refer to the other set. With a larger set (n > m), the old code
// dropped every neighbor index >= m and returned an incomplete edge list.
TEST(FastNeighborSearch, RejectsTreeBuiltOnOtherPoints) {
    vnl_matrix<double> A = MakeCloud(50, 3, 1), B = MakeCloud(200, 3, 2);
    std::vector<std::pair<int, int>> edges = {{0, 0}};
    auto tree_b = MakeTree(B);
    EXPECT_FALSE(FastNeighborSearch(*tree_b, A, 0.5, &edges));
    EXPECT_TRUE(edges.empty());

    // A copy with identical contents is a different matrix: also refused.
    vnl_matrix<double> A_copy = A;
    auto tree_copy = MakeTree(A_copy);
    EXPECT_FALSE(FastNeighborSearch(*tree_copy, A, 0.5, &edges));
}

// Every edge index must be a valid point of the searched set, and at a large
// scale every pair is found.
TEST(FastNeighborSearch, AllIndicesInRange) {
    vnl_matrix<double> A = MakeCloud(300, 3, 4);
    auto tree = MakeTree(A);
    std::vector<std::pair<int, int>> edges;
    ASSERT_TRUE(FastNeighborSearch(*tree, A, 10.0, &edges));
    EXPECT_EQ(edges.size(), 300u * 300u);
    for (const auto& e : edges) {
        ASSERT_GE(e.first, 0);  ASSERT_LT(e.first, 300);
        ASSERT_GE(e.second, 0); ASSERT_LT(e.second, 300);
    }
}

// ── FastSelfGaussTransform ───────────────────────────────────────────────────

// Large scale: self-transform via edges should match GaussTransform(A, A)
TEST(FastSelfGaussTransform, MatchesGaussTransformSelf) {
    vnl_matrix<double> A(4, 2);
    A(0,0)=0.1; A(0,1)=0.2;  A(1,0)=0.5; A(1,1)=0.3;
    A(2,0)=0.8; A(2,1)=0.7;  A(3,0)=0.3; A(3,1)=0.9;
    double scale = 5.0;

    auto tree = MakeTree(A);
    std::vector<std::pair<int, int>> edges;
    ASSERT_TRUE(FastNeighborSearch(*tree, A, scale, &edges));

    vnl_matrix<double> fast_grad(4, 2, 0.0);
    double fast  = FastSelfGaussTransform(A, edges, scale, fast_grad);

    vnl_matrix<double> exact_grad(4, 2, 0.0);
    double exact = GaussTransform(A, A, scale, exact_grad);

    EXPECT_NEAR(fast, exact, 1e-3);
}

// Gradient matches central finite differences (edge list held fixed during perturbation)
TEST(FastSelfGaussTransform, GradientNumericalCheck) {
    vnl_matrix<double> A(4, 2);
    A(0,0)=0.1; A(0,1)=0.2;  A(1,0)=0.5; A(1,1)=0.3;
    A(2,0)=0.8; A(2,1)=0.7;  A(3,0)=0.3; A(3,1)=0.9;
    double scale = 5.0;

    auto tree = MakeTree(A);
    std::vector<std::pair<int, int>> edges;
    ASSERT_TRUE(FastNeighborSearch(*tree, A, scale, &edges));

    vnl_matrix<double> grad(4, 2, 0.0);
    FastSelfGaussTransform(A, edges, scale, grad);

    const double eps = 1e-5;
    for (int i = 0; i < 4; ++i) {
        for (int d = 0; d < 2; ++d) {
            vnl_matrix<double> A_plus = A, A_minus = A;
            A_plus(i, d) += eps;
            A_minus(i, d) -= eps;
            vnl_matrix<double> g(4, 2, 0.0);
            double fp = FastSelfGaussTransform(A_plus,  edges, scale, g);
            g.fill(0.0);
            double fm = FastSelfGaussTransform(A_minus, edges, scale, g);
            double fd = (fp - fm) / (2.0 * eps);
            EXPECT_NEAR(grad(i, d), fd, 1e-4)
                << "Gradient mismatch at (" << i << ", " << d << ")";
        }
    }
}
