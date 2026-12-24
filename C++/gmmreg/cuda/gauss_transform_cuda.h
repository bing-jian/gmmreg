#ifndef GMMREG_CUDA_GAUSS_TRANSFORM_CUDA_H_
#define GMMREG_CUDA_GAUSS_TRANSFORM_CUDA_H_

// Optional GPU path for the cutoff Gauss transforms of the rigid, TPS and
// GRBF costs (the `gpu` config key). Built from gauss_transform_cuda.cu when
// CMake is configured with -DGMMREG_USE_CUDA=ON, and from
// gauss_transform_cuda_stub.cc otherwise, where CudaGaussTransformAvailable()
// is false and nothing runs on a GPU. This header needs no CUDA headers.
//
// The sums are those of FastGaussTransform (utils/fgt_utils.h): every
// (moving, fixed) pair within the cutoff radius, with the same scaling of the
// cost and gradient. Each pair's term is computed in single precision: points
// are converted to float relative to the centre of the scene's bounding box,
// so precision follows the extent of the data, not its distance from the
// origin. Each GPU thread sums one row, in tiles of 256 fixed points whose
// subtotals are added to a double total; rows are added on the host in index
// order. The result is therefore deterministic. Relative errors against the
// double CPU sums are about 1e-7 in the cost and 1e-7 to 1e-6 in the
// gradient (C++/cuda/bench_gauss_transform_cuda.cu).

#include <memory>
#include <string>

namespace gmmreg {

/// True if this build has the CUDA path and a CUDA device can be used.
bool CudaGaussTransformAvailable();

/// The name of the CUDA device used, or "" if none.
std::string CudaDeviceName();

/// The model-scene term and, optionally, the model-model term of the
/// registration costs, on the GPU. The scene is uploaded once; the moving
/// points at each evaluation. Points are rows of a row-major array, in 2 or 3
/// dimensions. Not copyable.
class CudaGaussTerms {
 public:
  CudaGaussTerms();
  ~CudaGaussTerms();
  CudaGaussTerms(const CudaGaussTerms&) = delete;
  CudaGaussTerms& operator=(const CudaGaussTerms&) = delete;

  /// Uploads the scene (n x dim). Returns false, leaving no scene, if there is
  /// no usable device, dim is not 2 or 3, n is 0, a coordinate is not finite,
  /// or a CUDA call fails.
  bool SetScene(const double* scene, int n, int dim);

  /// Whether SetScene last succeeded for this exact array.
  bool HasScene(const double* scene, int n, int dim) const;

  /// For `moving` (m x dim, dim as the scene's): *cross and cross_grad
  /// (m x dim) = cutoff Gauss transform against the scene, as
  /// FastGaussTransform(scene tree, moving, scale, grad) computes it. If
  /// `self` is not null, also *self and self_grad = against `moving` itself
  /// (all pairs, the diagonal included), as FastGaussTransform with a tree on
  /// `moving`. `cutoff` is the radius, scale * kDefaultEpsilonCoefficient. Returns
  /// false, writing nothing, without a scene or if a CUDA call fails.
  bool Compute(const double* moving, int m, double scale, double cutoff,
               double* cross, double* cross_grad, double* self,
               double* self_grad);

 private:
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

}  // namespace gmmreg

#endif  // GMMREG_CUDA_GAUSS_TRANSFORM_CUDA_H_
