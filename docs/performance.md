# Performance history

How fast each release is on the same cases, on one machine, in one session. Numbers measured in different sessions, or against whatever came just before a change, can't be multiplied together; these can be compared directly.

## How it was measured

[`C++/bench/perf_history.sh`](../C++/bench/perf_history.sh) builds each version's `gmmreg_api` library and links it with the current golden harness (`golden/golden_cases.cc` and `bench/bench_golden.cpp`). So every version runs the same cases, with the same configs, through the same scoring code. Every version since v1.0-vnl reads the TOML configs the harness writes. The cases are the current `C++/testdata` (see [Benchmarking on golden data](building.md#benchmarking-on-golden-data)) plus the scaling data from `make_scaling.py`. All settings are defaults: `single_precision` and `gpu` are off.

Measured 2026-12-24 on an AMD Ryzen 5 5600X (6 cores, 12 threads), in the gmmreg-builder image (Ubuntu 24.04, GCC 13.3). Versions:

| Version | What it adds |
| --- | --- |
| v1.0-vnl | The VXL/vnl code before the golden data and speedups. |
| v1.1-vnl | Hash grid Gauss transforms for rigid, TPS and GRBF; an AVX2/FMA kernel; EM without dense P matrices; `-ffast-math`. |
| v1.2-vnl | The opt-in GPU path (off here). |
| v1.3-vnl | The Google-style refactor (#52–#59) and fixes up to #67, including the quaternion gradient fix (#66). Measured at 33070b8; the library code is the same in the tag. |

Times are sums of per-case medians (3 runs at 12 threads, 1 run at 1 thread), in seconds. Run-to-run noise is up to about 10% of a total: two 1-thread runs of v1.0-vnl took 117 s and 128 s.

## Summary

| | v1.0-vnl → v1.3-vnl |
| --- | --- |
| TPS / GRBF, 20,000 points, 12 threads | 4.0–4.2× / 3.2× |
| TPS / GRBF, 5,000 points, 12 threads | 2.9× / 2.4–2.5× |
| EM-TPS / EM-GRBF, 5,000 points, 12 threads | 18.6× / 6.2× |
| Rigid, 20,000 points, 12 threads | 2.5× |
| Rigid on the dragon and bunny scans, 12 threads | 2.2× / 3.4× |
| Rigid on the lounge frames (2995 pairs, median per pair), 12 threads | 1.7× ([`lounge_results.md`](lounge_results.md)) |
| All default golden groups, 12 threads / 1 thread | 1.2× / 1.6× |

- **The gains grow with the number of points.** The golden cases are small (a few hundred points, apart from the scans), so their totals improve least. Most of their time is EM-GRBF, which hasn't changed.
- **EM-GRBF is the slowest method on the golden cases** (33 s of the 73 s total) and doesn't use more than one thread: it takes the same time at 1 and 12 threads. That makes it the next thing to look at.
- **The refactor didn't cost speed.** v1.2-vnl and v1.3-vnl are within noise everywhere, except rigid, which is about 20% faster on v1.3-vnl because of #66 (fewer optimizer evaluations).
- **Accuracy is unchanged** apart from the summation-order changes in v1.1 (tables below) and one more dragon success at 72° with #66.
- **The opt-ins add more:** at 20,000 points, `single_precision = 1` makes TPS 1.8–2.0×, GRBF 1.4× and rigid 2.1× faster, and the GPU path (`gpu = 1`) makes TPS 4.5×, GRBF 2.1× and rigid 5.8× faster than the default. On small point sets the GPU gains little. See [GPU and single precision](#gpu-and-single-precision).

## Results

### Scaling cases, 12 threads (seconds per registration)

| Method | Points | v1.0-vnl | v1.1-vnl | v1.2-vnl | v1.3-vnl | v1.0 → v1.3 |
| --- | --- | --- | --- | --- | --- | --- |
| rigid | 1,000 | 0.01 | 0.01 | 0.01 | 0.02 | - |
| rigid | 5,000 | 0.23 | 0.10 | 0.11 | 0.10 | 2.3× |
| rigid | 20,000 | 3.43 | 1.44 | 1.40 | 1.39 | 2.5× |
| tps_l2 | 1,000 | 0.82 | 0.48 | 0.46 | 0.49 | 1.7× |
| tps_l2 | 5,000 | 8.00 | 2.69 | 2.64 | 2.78 | 2.9× |
| tps_l2 | 20,000 | 123.1 | 30.0 | 29.4 | 29.6 | 4.2× |
| tps_kc | 1,000 | 0.76 | 0.50 | 0.49 | 0.52 | 1.5× |
| tps_kc | 5,000 | 7.66 | 2.53 | 2.60 | 2.61 | 2.9× |
| tps_kc | 20,000 | 119.1 | 30.0 | 29.9 | 29.5 | 4.0× |
| grbf_l2 | 1,000 | 1.07 | 0.70 | 0.62 | 0.63 | 1.7× |
| grbf_l2 | 5,000 | 13.4 | 5.65 | 5.27 | 5.40 | 2.5× |
| grbf_l2 | 20,000 | 189.7 | 58.4 | 58.3 | 59.4 | 3.2× |
| grbf_kc | 1,000 | 1.09 | 0.67 | 0.61 | 0.66 | 1.7× |
| grbf_kc | 5,000 | 13.4 | 5.60 | 5.24 | 5.52 | 2.4× |
| grbf_kc | 20,000 | 190.1 | 58.2 | 59.9 | 59.3 | 3.2× |
| em_tps | 1,000 | 2.39 | 0.29 | 0.28 | 0.28 | 8.7× |
| em_tps | 5,000 | 95.7 | 5.19 | 5.34 | 5.14 | 18.6× |
| em_grbf | 1,000 | 2.71 | 1.11 | 1.13 | 1.10 | 2.5× |
| em_grbf | 5,000 | 56.1 | 9.27 | 9.26 | 8.99 | 6.2× |

EM isn't run at 20,000 points: before v1.1, EM-GRBF took 17 minutes and 3 GB there, and EM-TPS was still running after 17 minutes at 9 GB.

### Default golden groups, 12 threads: total time per method (s)

| Method | v1.0-vnl | v1.1-vnl | v1.2-vnl | v1.3-vnl | v1.0 → v1.3 |
| --- | --- | --- | --- | --- | --- |
| rigid | 7.74 | 3.26 | 3.29 | 2.69 | 2.9× |
| tps_l2 | 13.3 | 12.3 | 12.0 | 11.9 | 1.1× |
| tps_kc | 13.4 | 12.2 | 12.1 | 12.0 | 1.1× |
| grbf_l2 | 7.13 | 5.50 | 4.97 | 5.28 | 1.4× |
| grbf_kc | 6.78 | 5.56 | 4.88 | 5.24 | 1.3× |
| em_tps | 5.33 | 2.10 | 2.11 | 2.10 | 2.5× |
| em_grbf | 33.9 | 33.6 | 33.5 | 33.6 | 1.0× |
| **all** | **87.6** | **74.6** | **72.8** | **72.8** | **1.2×** |

### Default golden groups, 12 threads: total time per group (s)

| Group | v1.0-vnl | v1.1-vnl | v1.2-vnl | v1.3-vnl | v1.0 → v1.3 |
| --- | --- | --- | --- | --- | --- |
| synthetic | 55.9 | 50.1 | 48.8 | 49.3 | 1.1× |
| road | 0.03 | 0.02 | 0.02 | 0.02 | 1.4× |
| neuropal-within | 10.7 | 9.31 | 9.10 | 9.04 | 1.2× |
| neuropal-across | 13.3 | 12.0 | 11.7 | 11.8 | 1.1× |
| dragon | 2.21 | 1.16 | 1.17 | 1.02 | 2.2× |
| bunny | 5.46 | 2.04 | 2.06 | 1.61 | 3.4× |

### Default golden groups, 1 thread: total time per method (s)

| Method | v1.0-vnl | v1.1-vnl | v1.2-vnl | v1.3-vnl | v1.0 → v1.3 |
| --- | --- | --- | --- | --- | --- |
| rigid | 38.1 | 15.6 | 15.7 | 12.3 | 3.1× |
| tps_l2 | 15.2 | 10.4 | 10.4 | 10.4 | 1.5× |
| tps_kc | 15.3 | 10.5 | 10.5 | 10.5 | 1.5× |
| grbf_l2 | 9.91 | 5.41 | 5.34 | 5.41 | 1.8× |
| grbf_kc | 10.1 | 5.38 | 5.39 | 5.46 | 1.9× |
| em_tps | 5.26 | 3.56 | 3.58 | 3.55 | 1.5× |
| em_grbf | 33.7 | 32.8 | 32.7 | 32.8 | 1.0× |
| **all** | **127.6** | **83.6** | **83.6** | **80.4** | **1.6×** |

### Accuracy

Mean RMS where versions differ by 0.01 or more; every other group and method gives the same result in all four versions. The v1.1 changes come from summing in a different order, which sends the optimizer down a slightly different path.

| Group | Method | v1.0-vnl | v1.1-vnl | v1.2-vnl | v1.3-vnl |
| --- | --- | --- | --- | --- | --- |
| synthetic (% of scale) | tps_l2 | 2.52 | 2.16 | 2.16 | 2.16 |
| synthetic | tps_kc | 2.60 | 2.55 | 2.55 | 2.55 |
| synthetic | grbf_l2 | 9.60 | 9.92 | 9.92 | 9.92 |
| synthetic | grbf_kc | 9.19 | 9.01 | 9.01 | 9.01 |
| neuropal-across (µm) | grbf_l2 | 6.78 | 6.89 | 6.89 | 6.89 |
| neuropal-across | tps_kc | 6.68 | 6.67 | 6.67 | 6.67 |
| neuropal-within (µm) | grbf_kc | 1.07 | 1.09 | 1.09 | 1.09 |
| neuropal-within | tps_kc | 0.80 | 0.81 | 0.81 | 0.81 |

Rigid 3-D successes (rotation error < 16.22°):

| Cases | v1.0-vnl | v1.1-vnl | v1.2-vnl | v1.3-vnl |
| --- | --- | --- | --- | --- |
| dragon, 24° | 15/15 | 15/15 | 15/15 | 15/15 |
| dragon, 48° | 10/15 | 10/15 | 10/15 | 10/15 |
| dragon, 72° | 7/15 | 7/15 | 7/15 | 8/15 |
| dragon, 96° | 0/15 | 0/15 | 0/15 | 0/15 |
| bunny (12 pairs, 5 outlier cases) | 11/17 | 11/17 | 11/17 | 11/17 |

## GPU and single precision

The tables above use the defaults. These are the two opt-ins, `single_precision = 1` and `gpu = 1` (see [Configuration files](building.md#configuration-files)), for the two releases that have the GPU path. Both versions were built with `-DGMMREG_USE_CUDA=ON` in the `gmmreg-builder-cuda` image and linked with the same harness. Measured 2026-12-24 on the same AMD Ryzen 5 5600X (12 threads) with an NVIDIA GeForce RTX 2080 Ti, single runs for the scaling cases, medians of 3 for the golden groups. EM methods don't use either opt-in and are left out.

### Scaling cases (seconds per registration)

| Method | Points | v1.2-vnl: default / single / GPU | v1.3-vnl: default / single / GPU | v1.3-vnl GPU vs default |
| --- | --- | --- | --- | --- |
| rigid | 5,000 | 0.11 / 0.06 / 0.04 | 0.10 / 0.06 / 0.07 | 1.4× |
| rigid | 20,000 | 1.96 / 0.71 / 0.22 | 1.44 / 0.69 / **0.25** | 5.8× |
| tps_l2 | 5,000 | 3.31 / 1.72 / 1.01 | 3.03 / 1.70 / 1.03 | 2.9× |
| tps_l2 | 20,000 | 29.9 / 16.8 / 7.2 | 33.6 / 17.1 / **7.5** | 4.5× |
| tps_kc | 5,000 | 2.57 / 1.83 / 1.12 | 2.63 / 1.76 / 1.11 | 2.4× |
| tps_kc | 20,000 | 30.3 / 16.6 / 6.6 | 29.9 / 16.7 / **6.5** | 4.6× |
| grbf_l2 | 5,000 | 5.55 / 4.48 / 3.39 | 5.76 / 4.70 / 3.48 | 1.7× |
| grbf_l2 | 20,000 | 59.5 / 41.4 / 28.5 | 59.4 / 41.2 / **27.9** | 2.1× |
| grbf_kc | 5,000 | 5.46 / 4.36 / 3.35 | 5.88 / 4.85 / 3.46 | 1.7× |
| grbf_kc | 20,000 | 60.5 / 42.3 / 27.8 | 59.6 / 41.2 / **27.9** | 2.1× |

### Golden groups and lounge frames, v1.3-vnl

| Cases | default | single | GPU |
| --- | --- | --- | --- |
| Default golden groups, rigid/TPS/GRBF methods only (total s) | 38.7 | 37.6 | 33.5 |
| Bunny, 17 rigid cases (total s) | 1.6 | 1.0 | 0.5 |
| Lounge, 2995 pairs (median ms per pair) | 5.6 | **4.4** | 5.1 |
| Lounge, 295 pairs (median ms per pair) | 19.6 | **16.3** | 16.9 |

- **The GPU pays off with the number of points.** At 20,000 points it is the fastest mode for every method: 4.5× for TPS, 5.8× for rigid. GRBF gains less (2.1×) because its matrix work on the CPU is the larger share.
- **On small point sets it gains little.** The golden cases (a few hundred points) are 13% faster in total, and the lounge frames (800–5,000 points) are faster with `single_precision` than on the GPU. The first registration in a process also pays about 0.2–0.4 s to start CUDA (the 1,000-point rigid case: 0.01 s on the CPU, 0.23 s on the GPU).
- **Accuracy is unchanged** within the summation differences: off-surface RMS on the scaling cases (0.34–0.73% of the shape's size) moves by at most 0.04 points; the dragon, bunny and road success counts are the same in all three modes; synthetic identification accuracy is 0.810 / 0.812 / 0.808 and NeuroPAL across-animal 0.402 / 0.403 / 0.407 (default / single / GPU).
- **v1.2-vnl and v1.3-vnl time the same** in each mode, except default rigid at 20,000 points (1.96 → 1.44 s), where #66 saves optimizer evaluations.

## Adding a row

At a release, run the script with the previous releases and the new one, in one session on an otherwise idle machine, and replace the tables above:

```bash
C++/bench/perf_history.sh /tmp/perf v1.0-vnl v1.1-vnl v1.2-vnl v1.3-vnl <new tag>
```

The `-vnl` versions need VXL, which the builder image no longer has. For those, first build the image that adds it: `docker build -f Dockerfile.builder-vxl -t gmmreg-builder-vxl .`; the script uses it when it exists.

It takes about an hour for four versions, most of it in v1.0-vnl's 20,000-point cases. `JOBS` picks a subset (`default`, `default1`, `scaling`, `emscaling`) and `THREADS` the thread count; see the script's header. Keep the machine, date and versions in "How it was measured" up to date.
