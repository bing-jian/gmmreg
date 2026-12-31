// CudaGaussTerms against the CPU cutoff sums (FastGaussTransform). Built in
// every configuration: without the CUDA path, or without a GPU, the GPU tests
// skip and the stub's behavior is checked instead.
#include "gmmreg/cuda/gauss_transform_cuda.h"

#include <gtest/gtest.h>

#include <cmath>
#include <random>
#include <vector>

#include "gmmreg/utils/kdtree_gauss_transform.h"

namespace gmmreg {
namespace {

PointSet<double> RandomPoints(int n, int dim, double offset, unsigned seed) {
  std::mt19937 rng(seed);
  std::normal_distribution<double> g(0.0, 1.0);
  PointSet<double> p(n, dim);
  for (int i = 0; i < n; ++i)
    for (int d = 0; d < dim; ++d) p(i, d) = offset + g(rng);
  return p;
}

double RelativeDiff(const PointSet<double>& a, const PointSet<double>& b) {
  double num = 0, den = 0;
  for (int i = 0; i < a.size(); ++i) {
    const double d = a.data()[i] - b.data()[i];
    num += d * d;
    den += b.data()[i] * b.data()[i];
  }
  return std::sqrt(num / den);
}

// The CPU cutoff sums: cross against `scene`, self against `moving`.
void CpuTerms(const PointSet<double>& moving, const PointSet<double>& scene, double scale,
              double* cross, PointSet<double>& cross_grad, double* self,
              PointSet<double>& self_grad) {
  NanoflannTree<double> scene_tree(scene), self_tree(moving);
  scene_tree.tree.buildIndex();
  self_tree.tree.buildIndex();
  cross_grad.resize(moving.rows(), moving.cols());
  self_grad.resize(moving.rows(), moving.cols());
  *cross = FastGaussTransform(scene_tree, moving, scale, cross_grad);
  *self = FastGaussTransform(self_tree, moving, scale, self_grad);
}

#define SKIP_WITHOUT_GPU()                                           \
  if (!CudaGaussTransformAvailable()) {                              \
    GTEST_SKIP() << "no CUDA path in this build, or no CUDA device"; \
  }

TEST(CudaGaussTerms, StubOrDeviceIsConsistent) {
#ifdef GMMREG_HAVE_CUDA
  if (CudaGaussTransformAvailable()) {
    EXPECT_FALSE(CudaDeviceName().empty());
  }
#else
  EXPECT_FALSE(CudaGaussTransformAvailable());
  EXPECT_EQ(CudaDeviceName(), "");
#endif
  if (!CudaGaussTransformAvailable()) {
    // Without a GPU nothing is computed and nothing is written.
    const PointSet<double> p = RandomPoints(10, 3, 0, 1);
    CudaGaussTerms gpu;
    EXPECT_FALSE(gpu.SetScene(p.data(), 10, 3));
    double cost = -1;
    PointSet<double> grad = PointSet<double>::Constant(10, 3, -1.0);
    EXPECT_FALSE(gpu.Compute(p.data(), 10, 0.5, 1.5, &cost, grad.data(), nullptr, nullptr));
    EXPECT_EQ(cost, -1);
    EXPECT_EQ(grad(0, 0), -1);
  }
}

// Float terms with double tile totals: relative errors near 1e-7 in the cost
// and up to about 1e-6 in the gradient on these sets.
TEST(CudaGaussTerms, MatchesCpuCutoffSums) {
  SKIP_WITHOUT_GPU();
  for (int dim : {2, 3}) {
    // Away from the origin too: the GPU works relative to the scene's centre.
    for (double offset : {0.0, 100.0}) {
      const PointSet<double> scene = RandomPoints(3000, dim, offset, 2);
      const PointSet<double> moving = RandomPoints(2000, dim, offset, 3);
      CudaGaussTerms gpu;
      ASSERT_TRUE(gpu.SetScene(scene.data(), scene.rows(), dim));
      EXPECT_TRUE(gpu.HasScene(scene.data(), scene.rows(), dim));
      for (double scale : {1.0, 0.3, 0.1, 0.03}) {
        SCOPED_TRACE(testing::Message()
                     << "dim " << dim << ", offset " << offset << ", scale " << scale);
        double cross_cpu, self_cpu, cross, self;
        PointSet<double> cg_cpu, sg_cpu, cg(2000, dim), sg(2000, dim);
        CpuTerms(moving, scene, scale, &cross_cpu, cg_cpu, &self_cpu, sg_cpu);
        ASSERT_TRUE(gpu.Compute(moving.data(), moving.rows(), scale,
                                scale * kDefaultEpsilonCoefficient, &cross, cg.data(), &self,
                                sg.data()));
        EXPECT_NEAR(cross, cross_cpu, 1e-5 * cross_cpu);
        EXPECT_NEAR(self, self_cpu, 1e-5 * self_cpu);
        EXPECT_LT(RelativeDiff(cg, cg_cpu), 1e-4);
        EXPECT_LT(RelativeDiff(sg, sg_cpu), 1e-4);
      }
    }
  }
}

TEST(CudaGaussTerms, CrossOnlyAndRepeatable) {
  SKIP_WITHOUT_GPU();
  const PointSet<double> scene = RandomPoints(5000, 3, 0, 4);
  const PointSet<double> moving = RandomPoints(4000, 3, 0, 5);
  CudaGaussTerms gpu;
  ASSERT_TRUE(gpu.SetScene(scene.data(), scene.rows(), 3));
  double c1, c2, s1;
  PointSet<double> g1(4000, 3), g2(4000, 3), sg(4000, 3);
  ASSERT_TRUE(gpu.Compute(moving.data(), 4000, 0.2, 0.2 * kDefaultEpsilonCoefficient, &c1,
                          g1.data(), nullptr, nullptr));
  ASSERT_TRUE(gpu.Compute(moving.data(), 4000, 0.2, 0.2 * kDefaultEpsilonCoefficient, &c2,
                          g2.data(), &s1, sg.data()));
  // Bit-identical: each row is summed in a fixed order.
  EXPECT_EQ(c1, c2);
  EXPECT_EQ(g1, g2);
}

TEST(CudaGaussTerms, RejectsBadScenes) {
  SKIP_WITHOUT_GPU();
  CudaGaussTerms gpu;
  PointSet<double> p = RandomPoints(20, 4, 0, 6);
  EXPECT_FALSE(gpu.SetScene(p.data(), 20, 4));
  EXPECT_FALSE(gpu.SetScene(p.data(), 0, 3));
  p(3, 1) = std::nan("");
  EXPECT_FALSE(gpu.SetScene(p.data(), 20, 3));
  double cost = -1;
  PointSet<double> grad = PointSet<double>::Constant(20, 3, -1.0);
  EXPECT_FALSE(gpu.Compute(p.data(), 20, 0.5, 1.5, &cost, grad.data(), nullptr, nullptr));
  EXPECT_EQ(cost, -1);
}

}  // namespace
}  // namespace gmmreg
