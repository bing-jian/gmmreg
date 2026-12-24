// Standalone GPU Gauss transform benchmark: dense (every pair, no cutoff),
// in float and double, in gmmreg's convention (FastGaussTransform's scaling):
//   cost = sum_ij exp(-|a_i - b_j|^2 / s^2) / (m n)
//   grad_i = -2 sum_j exp(...) (a_i - b_j) / (s^2 m n)
// One thread per moving point; fixed points are streamed through shared
// memory in tiles of 256. Each tile's terms are summed first, then added to
// the row's total: adding 20,000 float terms straight into one float gave
// relative errors near 1e-5, the per-tile subtotals bring them to ~1e-7.
// Each thread sums its row in index order and row sums are added on the host
// in index order, so results are deterministic. Times include uploading the
// moving points and downloading row sums and gradient, as an optimizer
// evaluation would. Not part of the CMake build yet.
//
// Build and run on the host (no VXL needed), e.g. for an RTX 2080 Ti:
//   nvcc -O3 -arch=sm_75 -std=c++17 -o bench_gauss_transform_cuda \
//        C++/bench/bench_gauss_transform_cuda.cu
//   python3 C++/testdata/scaling_data/make_scaling.py --sizes 20000
//   ./bench_gauss_transform_cuda C++/testdata/scaling_data/blob_20000_model.txt \
//        C++/testdata/scaling_data/blob_20000_scene.txt 20
#include <cuda_runtime.h>

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#define CK(x)                                                                   \
  do {                                                                          \
    cudaError_t e = (x);                                                        \
    if (e != cudaSuccess) {                                                     \
      fprintf(stderr, "%s:%d %s\n", __FILE__, __LINE__, cudaGetErrorString(e)); \
      exit(1);                                                                  \
    }                                                                           \
  } while (0)

static std::vector<double> Load(const char* path, int* rows) {
  std::ifstream in(path);
  std::vector<double> v;
  std::string line;
  *rows = 0;
  while (std::getline(in, line)) {
    std::istringstream ss(line);
    double x, y, z;
    if (ss >> x >> y >> z) {
      v.push_back(x);
      v.push_back(y);
      v.push_back(z);
      ++*rows;
    }
  }
  return v;
}

// gmmreg's Normalize: subtract the centroid, divide by RMS distance.
static void Normalize(std::vector<double>& p, int n) {
  double c[3] = {0, 0, 0};
  for (int i = 0; i < n; ++i)
    for (int d = 0; d < 3; ++d) c[d] += p[3 * i + d];
  for (int d = 0; d < 3; ++d) c[d] /= n;
  double ss = 0;
  for (int i = 0; i < n; ++i)
    for (int d = 0; d < 3; ++d) {
      p[3 * i + d] -= c[d];
      ss += p[3 * i + d] * p[3 * i + d];
    }
  const double s = std::sqrt(ss / n);
  for (auto& x : p) x /= s;
}

// Exp variant: 0 = __expf (fast intrinsic), 1 = expf (accurate) for float;
// double always uses exp.
template <int V>
__device__ inline float Exp(float x) {
  return V == 0 ? __expf(x) : expf(x);
}
template <int V>
__device__ inline double Exp(double x) {
  return exp(x);
}

constexpr int kTile = 256;

// T: point and term type. Acc: the row's running total. Each tile's terms are
// first summed in T, then the tile's subtotal is added to the Acc total, so
// with T = float, Acc = double there is one double add per 256 terms.
template <typename T, typename Acc, int V>
__global__ void DenseGT(const T* __restrict__ A, const T* __restrict__ B, int m, int n,
                        T neg_inv_s2, Acc* __restrict__ row, Acc* __restrict__ grad) {
  __shared__ T sb[3 * kTile];
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  T ax = 0, ay = 0, az = 0;
  if (i < m) {
    ax = A[3 * i];
    ay = A[3 * i + 1];
    az = A[3 * i + 2];
  }
  Acc sum = 0, gx = 0, gy = 0, gz = 0;
  for (int t = 0; t < n; t += kTile) {
    const int j = t + threadIdx.x;
    if (j < n) {
      sb[threadIdx.x] = B[3 * j];
      sb[kTile + threadIdx.x] = B[3 * j + 1];
      sb[2 * kTile + threadIdx.x] = B[3 * j + 2];
    }
    __syncthreads();
    const int cnt = min(kTile, n - t);
    T ts = 0, tx = 0, ty = 0, tz = 0;
#pragma unroll 8
    for (int k = 0; k < cnt; ++k) {
      const T dx = ax - sb[k], dy = ay - sb[kTile + k], dz = az - sb[2 * kTile + k];
      const T e = Exp<V>((dx * dx + dy * dy + dz * dz) * neg_inv_s2);
      ts += e;
      tx += e * dx;
      ty += e * dy;
      tz += e * dz;
    }
    sum += ts;
    gx += tx;
    gy += ty;
    gz += tz;
    __syncthreads();
  }
  if (i < m) {
    row[i] = sum;
    grad[3 * i] = gx;
    grad[3 * i + 1] = gy;
    grad[3 * i + 2] = gz;
  }
}

template <typename T, typename Acc, int V>
struct Gpu {
  int m, n;
  T *dA, *dB;
  Acc *drow, *dgrad;
  std::vector<T> hA;
  std::vector<Acc> row, grad;
  Gpu(const std::vector<double>& A, int m_, const std::vector<double>& B, int n_)
      : m(m_), n(n_), hA(A.begin(), A.end()), row(m), grad(3 * size_t(m)) {
    std::vector<T> hB(B.begin(), B.end());
    CK(cudaMalloc(&dA, sizeof(T) * 3 * m));
    CK(cudaMalloc(&dB, sizeof(T) * 3 * n));
    CK(cudaMalloc(&drow, sizeof(Acc) * m));
    CK(cudaMalloc(&dgrad, sizeof(Acc) * 3 * m));
    CK(cudaMemcpy(dB, hB.data(), sizeof(T) * 3 * n, cudaMemcpyHostToDevice));
  }
  ~Gpu() {
    cudaFree(dA);
    cudaFree(dB);
    cudaFree(drow);
    cudaFree(dgrad);
  }
  // One evaluation as the optimizer would call it: upload the moving points,
  // run, download row sums and gradient, finish on the host.
  double Eval(double s, std::vector<double>& g) {
    CK(cudaMemcpy(dA, hA.data(), sizeof(T) * 3 * m, cudaMemcpyHostToDevice));
    const T neg = T(-1.0 / (s * s));
    DenseGT<T, Acc, V><<<(m + kTile - 1) / kTile, kTile>>>(dA, dB, m, n, neg, drow, dgrad);
    CK(cudaGetLastError());
    CK(cudaMemcpy(row.data(), drow, sizeof(Acc) * m, cudaMemcpyDeviceToHost));
    CK(cudaMemcpy(grad.data(), dgrad, sizeof(Acc) * 3 * m, cudaMemcpyDeviceToHost));
    double c = 0;
    for (int i = 0; i < m; ++i) c += row[i];
    const double mn = double(m) * n;
    g.resize(3 * size_t(m));
    for (size_t k = 0; k < g.size(); ++k) g[k] = -2.0 * grad[k] / (s * s * mn);
    return c / mn;
  }
};

template <typename F>
static double TimeMs(F f, int reps) {
  f();  // warm-up
  double best = 1e30;
  for (int r = 0; r < reps; ++r) {
    auto t0 = std::chrono::steady_clock::now();
    f();
    auto t1 = std::chrono::steady_clock::now();
    best = std::min(best, std::chrono::duration<double, std::milli>(t1 - t0).count());
  }
  return best;
}

int main(int argc, char** argv) {
  if (argc < 3) {
    fprintf(stderr, "usage: %s model scene [reps]\n", argv[0]);
    return 1;
  }
  int m, n;
  auto A = Load(argv[1], &m), B = Load(argv[2], &n);
  const int reps = argc > 3 ? atoi(argv[3]) : 10;
  Normalize(A, m);
  Normalize(B, n);
  cudaDeviceProp prop;
  CK(cudaGetDeviceProperties(&prop, 0));
  printf("%s, m = %d, n = %d, best of %d (ms include upload of moving pts and download)\n",
         prop.name, m, n, reps);
  Gpu<float, float, 0> f_old(A, m, B, n);    // v1: float totals, __expf
  Gpu<float, double, 0> f_tile(A, m, B, n);  // per-tile double totals, __expf
  Gpu<float, double, 1> f_acc(A, m, B, n);   // per-tile double totals, expf
  Gpu<double, double, 0> gd(A, m, B, n);
  printf("relative error against GPU double (cost / gradient, RMS over all entries)\n");
  printf("%6s %24s %24s %24s %10s\n", "sigma", "float tot, __expf", "tile->double, __expf",
         "tile->double, expf", "double_ms");
  for (double s : {0.5, 0.3, 0.2, 0.1, 0.05, 0.02}) {
    std::vector<double> g_d, g;
    double c_d = 0, c = 0;
    const double td = TimeMs([&] { c_d = gd.Eval(s, g_d); }, 3);
    printf("%6.2f", s);
    auto report = [&](double t) {
      double num = 0, den = 0;
      for (size_t k = 0; k < g_d.size(); ++k) {
        num += (g[k] - g_d[k]) * (g[k] - g_d[k]);
        den += g_d[k] * g_d[k];
      }
      printf("  %5.2fms %7.1e/%7.1e", t, std::fabs(c - c_d) / std::fabs(c_d), std::sqrt(num / den));
    };
    report(TimeMs([&] { c = f_old.Eval(s, g); }, reps));
    report(TimeMs([&] { c = f_tile.Eval(s, g); }, reps));
    report(TimeMs([&] { c = f_acc.Eval(s, g); }, reps));
    printf(" %10.2f\n", td);
  }
  return 0;
}
