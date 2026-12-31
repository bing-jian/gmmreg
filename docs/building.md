# Building, testing and running gmmreg

*Last updated 2026-12-23.*

How to build the C++ code, run its tests and benchmarks, and run a registration. The project overview is in the [README](../README.md); the experiment pipelines are in [`expts/README.md`](../expts/README.md).

## Requirements

The C++ code needs CMake 3.14 or newer, a C++17 compiler with OpenMP, [GoogleTest](https://github.com/google/googletest) for the unit tests, and the vnl libraries of [VXL](https://vxl.github.io/) for matrix computation and numerical optimization. VXL is not packaged by the common Linux distributions, so it has to be built from source. Docker avoids that step.

The code is moving from vnl to the header-only [Eigen](https://eigen.tuxfamily.org/) library (see [`implementation_notes.md`](implementation_notes.md#moving-from-vnl-to-eigen)). CMake uses an installed Eigen 3.4 or newer if it finds one (for example Ubuntu's `libeigen3-dev`), and otherwise downloads Eigen 3.4.1 at configure time, so the first configure needs network access.

## With Docker (recommended)

The `gmmreg-builder` image (built from [`Dockerfile.builder`](../Dockerfile.builder): Ubuntu 24.04, the toolchain and a VXL build) has everything, and CI builds and tests with it. From the repository root:

```bash
docker run --rm --user "$(id -u):$(id -g)" -v "$PWD/C++:/workspace/C++" \
  ghcr.io/bing-jian/gmmreg-builder:latest \
  bash -c "cmake -B build -S . -DCMAKE_BUILD_TYPE=Release &&
           cmake --build build --parallel \$(nproc) &&
           ctest --test-dir build --output-on-failure"
```

`--user` makes the container write as you rather than as root. The executables land in `C++/build/`. They are built against the image's Ubuntu 24.04 libraries and need glibc 2.38 or newer to run outside it; on older systems run them in the container, for example:

```bash
docker run --rm --user "$(id -u):$(id -g)" -v "$PWD/C++:/workspace/C++" \
  -w /workspace/C++/testdata ghcr.io/bing-jian/gmmreg-builder:latest \
  ../build/gmmreg_demo ./fish_full.toml tps_l2
```

`make test` and `make compile` run the same build, but as root (the files they write are owned by root), and first rebuild the image locally from `Dockerfile.builder`, which compiles VXL and takes several minutes the first time.

## Without Docker

On Ubuntu 24.04 (other Linux systems need the equivalent packages), build VXL once, then point CMake at it with `VXL_DIR`:

```bash
sudo apt-get install -y build-essential cmake git libgtest-dev

git clone --depth 1 https://github.com/vxl/vxl.git
cmake -S vxl -B vxl-build -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=OFF \
      -DBUILD_TESTING=OFF -DVXL_BUILD_EXAMPLES=OFF
cmake --build vxl-build --parallel $(nproc)

git clone https://github.com/bing-jian/gmmreg.git
cd gmmreg/C++
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DVXL_DIR=$PWD/../../vxl-build
cmake --build build --parallel $(nproc)
ctest --test-dir build --output-on-failure
```

## With a GPU (optional)

The rigid, TPS and GRBF methods can sum their Gauss transforms on an NVIDIA GPU, in single precision, at every level but the last (the `gpu` key, see [Configuration files](#configuration-files)). The CUDA code is built only on request: configure with `-DGMMREG_USE_CUDA=ON`, which needs the CUDA toolkit, and set `CMAKE_CUDA_ARCHITECTURES` to your GPU's (default 75, Turing; `native` picks the GPU of the build machine). Without that option, or without a GPU when running, `gpu = 1` prints a warning and the CPU is used.

[`Dockerfile.builder-cuda`](../Dockerfile.builder-cuda) adds the CUDA 12.8 compiler to the `gmmreg-builder` image. Containers need the [NVIDIA Container Toolkit](https://docs.nvidia.com/datacenter/cloud-native/container-toolkit/latest/install-guide.html) on the host and `--gpus all`:

```bash
docker build -f Dockerfile.builder-cuda -t gmmreg-builder-cuda .
docker run --rm --gpus all --user "$(id -u):$(id -g)" -v "$PWD/C++:/workspace/C++" \
  gmmreg-builder-cuda \
  bash -c "cmake -B build-cuda -S . -DCMAKE_BUILD_TYPE=Release -DGMMREG_USE_CUDA=ON &&
           cmake --build build-cuda --parallel \$(nproc) &&
           ctest --test-dir build-cuda --output-on-failure"
```

The GPU tests (`gauss_transform_cuda_test`, `SyntheticGpuTest`) skip when no GPU is available. CI builds without CUDA.

## Source layout

Everything is under `C++/`, and includes are written from there (`#include "gmmreg/tps_registration.h"`).

| Folder | Contents |
| --- | --- |
| `gmmreg/` | The registration library `gmmreg_api`: one `*_registration` and one `*_cost_function` per method, the shared base and factory, and `gmmreg_api()`. |
| `gmmreg/utils/` | Gauss transforms (exact, k-d tree, hash grid), config reading, I/O and math helpers, each with its unit test. |
| `gmmreg/cuda/` | The optional GPU Gauss transform and the stub built without CUDA. |
| `apps/` | The programs: `gmmreg_demo`, `gmmreg_transform`, `seq_rigid3d` and the small tools. |
| `bench/` | Benchmarks: `bench_golden`, `bench_gauss_transform` and the standalone CUDA benchmark. |
| `golden/` | The golden cases shared by `bench_golden` and the accuracy tests. |
| `tests/` | Registration and accuracy tests that read `testdata/`. |
| `third_party/` | nanoflann, toml++ and the L-BFGS and L-BFGS-B optimizers. |

## Code style

The C++ code follows the [Google C++ Style Guide](https://google.github.io/styleguide/cppguide.html) with 100-column lines, as set in [`C++/.clang-format`](../C++/.clang-format). One exception: matrices keep the paper's names (`K`, `U`, `P`, `G`, `R`, ...). To format a file, run `clang-format -i --style=file` on it, with clang-format 18: CI's "Check formatting" job fails if any file in `gmmreg/`, `apps/`, `bench/`, `golden/` or `tests/` would change. The reformatting commit is listed in [`.git-blame-ignore-revs`](../.git-blame-ignore-revs); run `git config blame.ignoreRevsFile .git-blame-ignore-revs` once so `git blame` skips it (GitHub's blame view already does).

## Benchmarking on golden data

`bench_golden` runs the methods on the golden cases: data with known answers, in `C++/testdata`. It prints accuracy and time as Markdown tables, so a change can be judged on both. The cases are:

| Group | Cases | Data |
| --- | --- | --- |
| `synthetic` | Fish (2D) and face (3D) under known warps, each with no degradation, noise, outliers or a missing part. | [`synthetic_data`](../C++/testdata/synthetic_data/README.md) |
| `road` | The CMU road rotated by 30°, 60° and 90° and shifted, each with no degradation, noise, outliers or a missing part. Rigid only. | [`road_data`](../C++/testdata/road_data/README.md) |
| `neuropal-within` | 4 worms' neurons registered to a warped copy of themselves. | [`neuropal_data`](../C++/testdata/neuropal_data/README.md) |
| `neuropal-across` | 4 pairs of worms, with neurons matched by name. | [`neuropal_data`](../C++/testdata/neuropal_data/README.md) |
| `neuropal-across-all` | All 20 pairs of worms imaged in the same orientation. Not run by default. | [`neuropal_data`](../C++/testdata/neuropal_data/README.md) |
| `scaling` | One 3D warp sampled at 1k, 5k and 20k points, with a grid of control points, for timing at scale. Not run by default; generate the data with `scaling_data/make_scaling.py` first. | [`scaling_data`](../C++/testdata/scaling_data/README.md) |
| `dragon` | 15 scan pairs at each of 24°, 48°, 72° and 96° apart. Rigid only. | [`dragon_data`](../C++/testdata/dragon_data/README.md) |
| `bunny` | The Stanford bunny's six neighbouring scan pairs both ways, and `bun000` → `bun045` with 10–50% uniform outliers. Rigid only. | [`bunny_data`](../C++/testdata/bunny_data/README.md) |
| `lounge`, `lounge-all` | Stanford lounge depth frames, each registered to the frame 5 later: 295 pairs (frames 1–300) or all 2995, with the settings of [`lounge_results.md`](lounge_results.md). Rigid only. Not run by default; generate the frames with `lounge_data/make_lounge.py --all` first. | [`lounge_data`](../C++/testdata/lounge_data/README.md) |

From `C++/testdata`, after building:

```bash
OMP_NUM_THREADS=1 ../build/bench_golden                       # all default groups and methods
../build/bench_golden --groups synthetic --methods tps_l2,tps_kc --repeat 5
../build/bench_golden --groups neuropal-across-all --csv results.csv
```

Options:
- `--repeat N` reports the median time of N runs. Accuracy doesn't depend on it, nor on the thread count.
- `--csv` writes one row per case and method.
- `--verbose` keeps the registration code's own progress output.
- `--single_precision` and `--gpu` set the config keys of those names (see [Configuration files](#configuration-files)).

To compare releases with each other, `C++/bench/perf_history.sh` runs this benchmark on several git refs in one session; results are in [`performance.md`](performance.md).

The accuracy tests (`synthetic_test`, `road_test`, `neuropal_test`, `dragon_test`, `bunny_test`, `lounge_test`) run the same cases through the same code, in `C++/golden/`.

## Running a registration

The executable `gmmreg_demo` takes a configuration file and a method name: `rigid`, `tps_l2`, `tps_kc`, `grbf_l2`, `grbf_kc`, `em_tps` or `em_grbf` (case does not matter). Run it without arguments for a description of each method. [`algorithms.md`](algorithms.md) illustrates how each one works. From `C++/`, after building:

```bash
cd ../data
../C++/build/gmmreg_demo ./fish_full.ini tps_l2
../C++/build/gmmreg_demo ./face.ini tps_l2
cd ../C++/testdata
../build/gmmreg_demo ./fish_full.toml tps_l2
```

The transformed model is written to the file the config names (`transformed_model.txt` in these examples). Configs that set `output_json`, like those in `C++/testdata`, also get a JSON summary with the parameters and timings.

## Configuration files

Configuration files can be TOML (`.toml`) or INI (any other extension); both use the same sections and keys. For examples, see [`C++/testdata`](../C++/testdata), which has both formats, and the INI files in [`data`](../data). TOML configs are checked strictly: a misspelled section or key is reported with its line number instead of being silently ignored. To convert an existing INI config, run `python3 C++/tools/ini_to_toml.py config.ini`, which writes `config.toml` and keeps the comments. For example, the `[GMMREG_OPT]` section of a TOML config:

```toml
[GMMREG_OPT]
normalize = 1
level = 4
sigma = [0.3, 0.2, 0.1, 0.05]
max_function_evals = [100, 200, 300, 400]
```

For large point sets, `single_precision = 1` in `[GMMREG_OPT]` (default 0) lets the rigid, TPS and GRBF methods sum their Gauss transforms in single precision at every level but the last, on CPUs with AVX2 and FMA, wherever they use the hash grid. At 20,000 points it makes TPS and GRBF about 1.5–2× faster ([`scaling_data`](../C++/testdata/scaling_data/README.md)). The result changes slightly, about as much as from a small change to the starting point.

`gpu = 1` (default 0) runs those sums on the GPU instead, at the same levels, if the build has the CUDA path and a GPU is present (see [With a GPU](#with-a-gpu-optional)); `single_precision` then has no effect, since the last level runs in double on the CPU either way. On an RTX 2080 Ti, at 20,000 points with 12 CPU threads, TPS goes from 31 s to 7–8 s and GRBF from 57–65 s to 30–37 s; GRBF's last level, on the CPU, takes most of the rest. The result changes about as much as with `single_precision`.
