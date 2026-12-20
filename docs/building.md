# Building, testing and running gmmreg

*Last updated 2026-12-19.*

How to build the C++ code, run its tests, and run a registration. The project overview is in the [README](../README.md); the experiment pipelines are in [`expts/README.md`](../expts/README.md).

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

## Running a registration

The executable `gmmreg_demo` takes a configuration file and a method name: `rigid`, `tps_l2`, `tps_kc`, `grbf_l2`, `grbf_kc`, `em_tps` or `em_grbf` (case does not matter). Run it without arguments for a description of each method. From `C++/`, after building:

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
