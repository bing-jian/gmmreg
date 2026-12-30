// Built instead of gauss_transform_cuda.cu when GMMREG_USE_CUDA is off: no
// GPU path, so the `gpu` config key falls back to the CPU.
#include "gmmreg/cuda/gauss_transform_cuda.h"

namespace gmmreg {

bool CudaGaussTransformAvailable() { return false; }

std::string CudaDeviceName() { return ""; }

struct CudaGaussTerms::Impl {};

CudaGaussTerms::CudaGaussTerms() = default;
CudaGaussTerms::~CudaGaussTerms() = default;

bool CudaGaussTerms::SetScene(const double*, int, int) { return false; }

bool CudaGaussTerms::HasScene(const double*, int, int) const { return false; }

bool CudaGaussTerms::Compute(const double*, int, double, double, double*, double*, double*,
                             double*) {
  return false;
}

}  // namespace gmmreg
