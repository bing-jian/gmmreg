#!/usr/bin/env bash
# Times several versions of gmmreg on the same golden cases, on this machine,
# in one session. See docs/performance.md.
#
# Usage: C++/bench/perf_history.sh OUT_DIR REF [REF...]
#   e.g. C++/bench/perf_history.sh /tmp/perf v1.0-vnl v1.2-vnl master
#
# For each git REF this builds that version's gmmreg_api library and links it
# with this checkout's golden harness (golden/golden_cases.cc and
# bench/bench_golden.cpp), so every version runs the same cases through the
# same scoring code. Every version since v1.0-vnl reads the TOML configs the
# harness writes and exports gmmreg_api(config, method). The cases are this
# checkout's C++/testdata, plus the scaling data from make_scaling.py.
#
# Jobs (set JOBS to run a subset), each run once per REF, one after another:
#   default    the default groups, all methods, THREADS threads, --repeat 3
#   default1   the default groups, all methods, 1 thread
#   scaling    the scaling group (1k, 5k, 20k points), rigid, TPS and GRBF
#   emscaling  the scaling group at 1k and 5k points, EM-TPS and EM-GRBF
#              (EM before v1.1 needs over 17 minutes and 9 GB at 20k points)
# THREADS defaults to the number of CPUs. Builds and runs use IMAGE, by default
# the first of gmmreg-builder-vxl, gmmreg-builder (both local) and
# ghcr.io/bing-jian/gmmreg-builder that exists. Versions up to v1.3-vnl need
# VXL, which Dockerfile.builder-vxl adds to the builder image. Needs python3
# with numpy. Each job writes OUT_DIR/<ref>_<job>.csv and .md; at the
# end bench/perf_report.py prints the tables. The whole run takes about an
# hour for four versions, most of it in the 20k-point cases of old versions.
set -euo pipefail

[ $# -ge 2 ] || { sed -n 2,26p "$0"; exit 2; }
OUT="$(mkdir -p "$1" && cd "$1" && pwd)"; shift
REPO="$(git -C "$(dirname "$0")" rev-parse --show-toplevel)"
JOBS="${JOBS:-default default1 scaling emscaling}"
THREADS="${THREADS:-$(nproc)}"
if [ -z "${IMAGE:-}" ]; then
  for IMAGE in gmmreg-builder-vxl:latest gmmreg-builder:latest \
               ghcr.io/bing-jian/gmmreg-builder:latest; do
    docker image inspect "$IMAGE" >/dev/null 2>&1 && break
  done
fi
for ref in "$@"; do
  if git -C "$REPO" show "$ref:C++/CMakeLists.txt" | grep -q "find_package(VXL)" &&
     ! docker run --rm "$IMAGE" test -d /vxl-build; then
    echo "$ref needs VXL, which $IMAGE lacks: build the image of Dockerfile.builder-vxl" >&2
    exit 1
  fi
done

# The harness, taken from this checkout. The shim header declares the one
# entry point every version exports, so the harness doesn't depend on where
# a version keeps its headers.
H="$OUT/harness"
rm -rf "$H" && mkdir -p "$H/golden" "$H/include/gmmreg/utils"
cp "$REPO/C++/golden/golden_cases.h" "$REPO/C++/golden/golden_cases.cc" "$H/golden/"
cp "$REPO/C++/bench/bench_golden.cpp" "$H/"
cp "$REPO/C++/gmmreg/utils/io_utils.h" "$REPO/C++/gmmreg/utils/eigen_types.h" \
   "$H/include/gmmreg/utils/"
cat > "$H/include/gmmreg/gmmreg_api.h" <<'EOF'
#ifndef PERF_HISTORY_GMMREG_API_H_
#define PERF_HISTORY_GMMREG_API_H_
extern "C" int gmmreg_api(const char* config_file, const char* method);
#endif
EOF
cat > "$H/harness.cmake" <<'EOF'

# perf_history.sh: the golden harness linked against this version's gmmreg_api.
# The harness uses Eigen, which versions up to v1.3-vnl don't provide.
if(NOT GMMREG_EIGEN_INCLUDE_DIR)
  find_package(Eigen3 QUIET NO_MODULE)
  if(TARGET Eigen3::Eigen AND Eigen3_VERSION VERSION_GREATER_EQUAL 3.4)
    get_target_property(GMMREG_EIGEN_INCLUDE_DIR Eigen3::Eigen INTERFACE_INCLUDE_DIRECTORIES)
  else()
    include(FetchContent)
    FetchContent_Declare(eigen
        URL https://gitlab.com/libeigen/eigen/-/archive/5.0.1/eigen-5.0.1.tar.gz
        URL_HASH SHA256=e9c326dc8c05cd1e044c71f30f1b2e34a6161a3b6ecf445d56b53ff1669e3dec
        SOURCE_SUBDIR headers-only)
    FetchContent_MakeAvailable(eigen)
    set(GMMREG_EIGEN_INCLUDE_DIR ${eigen_SOURCE_DIR})
  endif()
endif()
include_directories(SYSTEM ${GMMREG_EIGEN_INCLUDE_DIR})
add_library(perf_golden STATIC ${CMAKE_SOURCE_DIR}/harness/golden/golden_cases.cc)
target_include_directories(perf_golden BEFORE PRIVATE ${CMAKE_SOURCE_DIR}/harness/include
                           ${CMAKE_SOURCE_DIR}/harness)
target_link_libraries(perf_golden gmmreg_api)
add_executable(perf_bench ${CMAKE_SOURCE_DIR}/harness/bench_golden.cpp)
target_include_directories(perf_bench BEFORE PRIVATE ${CMAKE_SOURCE_DIR}/harness/include
                           ${CMAKE_SOURCE_DIR}/harness)
target_link_libraries(perf_bench perf_golden)
EOF

# The cases: this checkout's testdata with the scaling data, and a copy
# without the 20k-point files for the EM job.
rm -rf "$OUT/testdata" "$OUT/testdata_small"
cp -r "$REPO/C++/testdata" "$OUT/testdata"
(cd "$OUT/testdata/scaling_data" && python3 make_scaling.py >/dev/null)
cp -r "$OUT/testdata" "$OUT/testdata_small"
rm -f "$OUT/testdata_small/scaling_data/blob_20000_"*

for ref in "$@"; do
  tag="${ref//\//_}"
  src="$OUT/src_$tag"
  rm -rf "$src" && mkdir -p "$src" "$OUT/bin_$tag"
  git -C "$REPO" archive "$ref" C++ | tar -x -C "$src"
  cp -r "$H" "$src/C++/harness"
  cat "$H/harness.cmake" >> "$src/C++/CMakeLists.txt"
  echo "== build $ref"
  docker run --rm -u "$(id -u):$(id -g)" -v "$src/C++:/src:ro" -v "$OUT/bin_$tag:/out" "$IMAGE" \
    bash -c 'cp -r /src /tmp/w && cd /tmp/w && rm -rf build* &&
      cmake -B b -S . -DCMAKE_BUILD_TYPE=Release >/tmp/cmake.log 2>&1 || { tail -20 /tmp/cmake.log; exit 1; }
      cmake --build b --parallel "$(nproc)" --target perf_bench >/tmp/build.log 2>&1 ||
        { grep -E "error|undefined" /tmp/build.log | head -20; exit 1; }
      cp b/perf_bench /out/'
done

for ref in "$@"; do
  tag="${ref//\//_}"
  for job in $JOBS; do
    case $job in
      default) td=testdata; thr=$THREADS; args="--repeat 3" ;;
      default1) td=testdata; thr=1; args="" ;;
      scaling) td=testdata; thr=$THREADS
        args="--groups scaling --methods rigid,tps_l2,tps_kc,grbf_l2,grbf_kc" ;;
      emscaling) td=testdata_small; thr=$THREADS; args="--groups scaling --methods em_tps,em_grbf" ;;
      *) echo "unknown job $job"; exit 2 ;;
    esac
    echo "== $ref $job"
    docker run --rm -u "$(id -u):$(id -g)" -v "$OUT/bin_$tag:/bin_t:ro" -v "$OUT/$td:/td:ro" \
      -v "$OUT:/res" "$IMAGE" bash -c "cp -r /td /tmp/td && cd /tmp/td &&
        OMP_NUM_THREADS=$thr /bin_t/perf_bench $args --csv /res/${tag}_${job}.csv" \
      > "$OUT/${tag}_${job}.md" 2>&1
  done
done

python3 "$REPO/C++/bench/perf_report.py" "$OUT" "$THREADS" "$@"
