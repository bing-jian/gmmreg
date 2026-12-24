// CUDA implementation of CudaGaussTerms; see gauss_transform_cuda.h.
#include "gmmreg/cuda/gauss_transform_cuda.h"

#include <cuda_runtime.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

namespace gmmreg {
namespace {

constexpr int kTile = 256;  // threads per block, and fixed points per tile

// Returns true if `e` is cudaSuccess; otherwise prints it once per call site
// kind and returns false.
bool Ok(cudaError_t e, const char* what) {
  if (e == cudaSuccess) return true;
  std::fprintf(stderr, "gmmreg GPU: %s failed: %s\n", what,
               cudaGetErrorString(e));
  return false;
}

// One thread per moving point. A and B are stored per coordinate (A[d * m +
// i]). Terms are computed in float; each tile's subtotal is added to a
// double total, in index order, so the result is deterministic. Pairs beyond
// the cutoff (d2 > r2) add nothing, as in FastGaussTransform.
template <int kDim>
__global__ void CutoffGaussKernel(const float* __restrict__ A,
                                  const float* __restrict__ B, int m, int n,
                                  float neg_inv_s2, float r2,
                                  double* __restrict__ row,
                                  double* __restrict__ grad) {
  __shared__ float sb[kDim * kTile];
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  float a[kDim];
  for (int d = 0; d < kDim; ++d) a[d] = i < m ? A[d * m + i] : 0.f;
  double sum = 0, g[kDim];
  for (int d = 0; d < kDim; ++d) g[d] = 0;
  for (int t = 0; t < n; t += kTile) {
    const int j = t + threadIdx.x;
    if (j < n) {
      for (int d = 0; d < kDim; ++d) sb[d * kTile + threadIdx.x] = B[d * n + j];
    }
    __syncthreads();
    const int cnt = min(kTile, n - t);
    float ts = 0, tg[kDim];
    for (int d = 0; d < kDim; ++d) tg[d] = 0;
#pragma unroll 8
    for (int k = 0; k < cnt; ++k) {
      float diff[kDim], d2 = 0;
      for (int d = 0; d < kDim; ++d) {
        diff[d] = a[d] - sb[d * kTile + k];
        d2 += diff[d] * diff[d];
      }
      const float e = d2 <= r2 ? __expf(d2 * neg_inv_s2) : 0.f;
      ts += e;
      for (int d = 0; d < kDim; ++d) tg[d] += e * diff[d];
    }
    sum += ts;
    for (int d = 0; d < kDim; ++d) g[d] += tg[d];
    __syncthreads();
  }
  if (i < m) {
    row[i] = sum;
    for (int d = 0; d < kDim; ++d) grad[size_t(i) * kDim + d] = g[d];
  }
}

int DeviceCount() {
  static const int count = [] {
    int c = 0;
    if (cudaGetDeviceCount(&c) != cudaSuccess) {
      cudaGetLastError();  // clear the error
      c = 0;
    }
    return c;
  }();
  return count;
}

template <typename T>
bool Resize(T** p, size_t* cap, size_t count, const char* what) {
  if (count <= *cap) return true;
  if (*p) cudaFree(*p);
  *p = nullptr;
  *cap = 0;
  if (!Ok(cudaMalloc(p, sizeof(T) * count), what)) return false;
  *cap = count;
  return true;
}

}  // namespace

bool CudaGaussTransformAvailable() { return DeviceCount() > 0; }

std::string CudaDeviceName() {
  if (!CudaGaussTransformAvailable()) return "";
  cudaDeviceProp prop;
  if (cudaGetDeviceProperties(&prop, 0) != cudaSuccess) return "";
  return prop.name;
}

struct CudaGaussTerms::Impl {
  int n = 0, dim = 0;
  const double* scene_ptr = nullptr;
  double origin[3] = {0, 0, 0};
  float* d_scene = nullptr;
  size_t scene_cap = 0;
  float* d_moving = nullptr;
  size_t moving_cap = 0;
  double *d_row = nullptr, *d_grad = nullptr;
  size_t row_cap = 0, grad_cap = 0;
  std::vector<float> h_moving;
  std::vector<double> h_row, h_grad;

  ~Impl() {
    cudaFree(d_scene);
    cudaFree(d_moving);
    cudaFree(d_row);
    cudaFree(d_grad);
  }

  // Runs one term of moving (on the device) against B (n_b points) and
  // finishes it on the host: *cost and grad (m x dim) as FastGaussTransform.
  bool Term(const float* d_b, int m, int n_b, double scale, double cutoff,
            double* cost, double* grad) {
    const float neg_inv_s2 = float(-1.0 / (scale * scale));
    const float r2 = float(cutoff * cutoff);
    const int blocks = (m + kTile - 1) / kTile;
    if (dim == 2) {
      CutoffGaussKernel<2><<<blocks, kTile>>>(d_moving, d_b, m, n_b,
                                              neg_inv_s2, r2, d_row, d_grad);
    } else {
      CutoffGaussKernel<3><<<blocks, kTile>>>(d_moving, d_b, m, n_b,
                                              neg_inv_s2, r2, d_row, d_grad);
    }
    if (!Ok(cudaGetLastError(), "kernel launch")) return false;
    h_row.resize(m);
    h_grad.resize(size_t(m) * dim);
    if (!Ok(cudaMemcpy(h_row.data(), d_row, sizeof(double) * m,
                       cudaMemcpyDeviceToHost),
            "copy of row sums") ||
        !Ok(cudaMemcpy(h_grad.data(), d_grad, sizeof(double) * m * dim,
                       cudaMemcpyDeviceToHost),
            "copy of gradient")) {
      return false;
    }
    double total = 0;
    for (int i = 0; i < m; ++i) total += h_row[i];
    const double mn = double(m) * n_b;
    const double f = -2.0 / (scale * scale * mn);
    for (size_t k = 0; k < h_grad.size(); ++k) grad[k] = f * h_grad[k];
    *cost = total / mn;
    return true;
  }
};

CudaGaussTerms::CudaGaussTerms() : impl_(new Impl) {}
CudaGaussTerms::~CudaGaussTerms() = default;

bool CudaGaussTerms::SetScene(const double* scene, int n, int dim) {
  Impl& s = *impl_;
  s.n = 0;
  s.scene_ptr = nullptr;
  if (!CudaGaussTransformAvailable() || (dim != 2 && dim != 3) || n <= 0) {
    return false;
  }
  double lo[3], hi[3];
  for (int d = 0; d < dim; ++d) lo[d] = hi[d] = scene[d];
  for (int i = 0; i < n; ++i) {
    for (int d = 0; d < dim; ++d) {
      const double v = scene[size_t(i) * dim + d];
      if (!std::isfinite(v)) return false;
      lo[d] = std::min(lo[d], v);
      hi[d] = std::max(hi[d], v);
    }
  }
  for (int d = 0; d < dim; ++d) s.origin[d] = 0.5 * (lo[d] + hi[d]);
  std::vector<float> h(size_t(n) * dim);
  for (int i = 0; i < n; ++i) {
    for (int d = 0; d < dim; ++d) {
      h[size_t(d) * n + i] = float(scene[size_t(i) * dim + d] - s.origin[d]);
    }
  }
  if (!Resize(&s.d_scene, &s.scene_cap, h.size(), "scene allocation") ||
      !Ok(cudaMemcpy(s.d_scene, h.data(), sizeof(float) * h.size(),
                     cudaMemcpyHostToDevice),
          "scene upload")) {
    return false;
  }
  s.n = n;
  s.dim = dim;
  s.scene_ptr = scene;
  return true;
}

bool CudaGaussTerms::HasScene(const double* scene, int n, int dim) const {
  return impl_->n > 0 && impl_->scene_ptr == scene && impl_->n == n &&
         impl_->dim == dim;
}

bool CudaGaussTerms::Compute(const double* moving, int m, double scale,
                             double cutoff, double* cross, double* cross_grad,
                             double* self, double* self_grad) {
  Impl& s = *impl_;
  if (s.n == 0 || m <= 0) return false;
  const int dim = s.dim;
  s.h_moving.resize(size_t(m) * dim);
  for (int i = 0; i < m; ++i) {
    for (int d = 0; d < dim; ++d) {
      s.h_moving[size_t(d) * m + i] =
          float(moving[size_t(i) * dim + d] - s.origin[d]);
    }
  }
  if (!Resize(&s.d_moving, &s.moving_cap, s.h_moving.size(),
              "moving allocation") ||
      !Resize(&s.d_row, &s.row_cap, size_t(m), "row allocation") ||
      !Resize(&s.d_grad, &s.grad_cap, size_t(m) * dim,
              "gradient allocation") ||
      !Ok(cudaMemcpy(s.d_moving, s.h_moving.data(),
                     sizeof(float) * s.h_moving.size(),
                     cudaMemcpyHostToDevice),
          "moving upload")) {
    return false;
  }
  // Compute into temporaries so that a failure writes nothing.
  double c = 0, sc = 0;
  std::vector<double> cg(size_t(m) * dim), sg;
  if (!s.Term(s.d_scene, m, s.n, scale, cutoff, &c, cg.data())) return false;
  if (self) {
    sg.resize(size_t(m) * dim);
    if (!s.Term(s.d_moving, m, m, scale, cutoff, &sc, sg.data())) return false;
  }
  *cross = c;
  std::copy(cg.begin(), cg.end(), cross_grad);
  if (self) {
    *self = sc;
    std::copy(sg.begin(), sg.end(), self_grad);
  }
  return true;
}

}  // namespace gmmreg
