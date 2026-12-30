# GMMReg-Rigid on the Stanford lounge dataset

Pairwise rigid registration on depth frames of the [Stanford lounge dataset](http://qianyi.info/scenedata.html): each frame registered to the frame 5 later. The first section is a rerun with the current code (2026-12-24); the rest is the original record, measured with an earlier version of the code (test environment below). To rerun: `python3 C++/testdata/lounge_data/make_lounge.py --all`, then `bench_golden --groups lounge,lounge-all` from `C++/testdata` (see [`lounge_data`](../C++/testdata/lounge_data/README.md)). `expts/lounge` runs the same experiment with `seq_rigid3d`.

## Rerun with the current code (2026-12-24)

Same frames (0.065 m voxel grid, reproducing the original preparation to within 0.001 mm), same settings (`expts/lounge.ini`: no normalization, σ = 0.1 then 0.05 m, 20 function evaluations each), same error measure. Measured with `bench_golden`'s `lounge` groups on an AMD Ryzen 5 5600X (12 threads), for v1.0-vnl (before this year's speedups) and v1.3-vnl. Times are the registration's own, without file I/O; the original record's are presumably the same (`elapsed_time_in_ms`).

**295 pairs (frames 1-300):**

| | Original record (i7-6850K) | v1.0-vnl, 12 threads | v1.3-vnl, 12 threads | v1.3-vnl, 1 thread |
| --- | --- | --- | --- | --- |
| Rotation error, avg / median / max (°) | 0.96 / 0.60 / 9.08 | 0.97 / 0.61 / 9.07 | 0.96 / 0.61 / 9.07 | same as 12 threads |
| Time per pair, avg / median (ms) | 120.1 / 116.6 | 27.7 / 26.6 | **20.9 / 19.5** | 91.4 / 97.7 |

**2995 pairs (all 3000 frames):**

| | Original record (i7-6850K) | v1.0-vnl, 12 threads | v1.3-vnl, 12 threads | v1.3-vnl, 1 thread |
| --- | --- | --- | --- | --- |
| Rotation error, avg / median / max (°) | 0.65 / 0.41 / 19.49 | 0.65 / 0.41 / 19.51 | 0.65 / 0.41 / 19.51 | same as 12 threads |
| Time per pair, avg / median (ms) | 76.2 / 60.1 | 14.7 / 9.4 | **10.2 / 5.7** | 45.1 / 25.8 |
| Median frames per second | ~16 | ~106 | **~176** | ~39 |

- **Accuracy is the same as in the original record**, to the second decimal: the algorithm and settings haven't changed, and neither has the answer. 95 of the 2995 pairs are off by more than 2°, 30 by more than 5°, and 4 by more than 16.22° (the paper's success criterion); the worst, 19.5°, is a pair whose camera turned 19°. The original record's note still applies: downsampling every frame to about 5000 points, instead of a fixed voxel size, avoids most of these.
- **Time per pair: 6× (295 pairs) and 10.6× (2995 pairs) faster in the median than the original record**, but that compares different machines. On the same machine, v1.3-vnl is 1.4× (295 pairs) and 1.7× (2995 pairs) faster than v1.0-vnl in the median; the rest is the newer CPU and the code before v1.0-vnl. v1.1-vnl and v1.2-vnl time the same as v1.3-vnl (median 19.2 and 5.7 ms): the gain came with v1.1's hash grid Gauss transform.
- Even on one thread, v1.3-vnl's median (25.8 ms on 2995 pairs) is under half the original record's.
- Errors per pair are the same in v1.0-vnl and v1.3-vnl except for small differences from the order of summation (111 of 2995 pairs differ by more than 0.05°, at most 1.6°).

**With the opt-ins** (v1.3-vnl, 12 threads, with an RTX 2080 Ti for `gpu = 1`; see [GPU and single precision](performance.md#gpu-and-single-precision)):

| Median time per pair (ms) | default | `single_precision = 1` | `gpu = 1` |
| --- | --- | --- | --- |
| 295 pairs | 19.6 | **16.3** | 16.9 |
| 2995 pairs | 5.6 | **4.4** | 5.1 |

The frames are small (800–5,000 points), so the GPU gains little over the CPU and single precision is the faster opt-in. Rotation errors are the same in all three modes (median 0.41°, average 0.65–0.66° on 2995 pairs).

## Original record

* Example:  Registering 2nd frame (source, in red) and 12th frame (target, in green), the transformed source is in blue. 

Before| Registration | After|
--|------|---------------|
 <img src="../expts/lounge_before_reg.png" width="640"> |  <img src="../expts/lounge_reg_sparse.png" width="640"> |  <img src="../expts/lounge_after_reg_dense.png" width="640"> | 

```
Transformation estimated by gmmreg:
[[ 0.979206  -0.0376796  0.199341  -0.174986 ]
 [ 0.0348325  0.999235   0.0177716  0.106985 ]
 [-0.199858  -0.0104585  0.979769  -0.191445 ]
 [ 0.         0.         0.         1.       ]]
Transformation from ground truth:
[[ 0.98046985 -0.0365099   0.19324962 -0.16860252]
 [ 0.03337988  0.99925376  0.01942979  0.10915275]
 [-0.19381476 -0.01259967  0.9809579  -0.19450066]
 [ 0.          0.          0.          1.        ]]
('pose difference (in degrees) before alignment:', 11.379813087519903)
('pose difference (in degrees) after alignment:', 0.37620688052421786)
```

* Test environment and setting
    * CPU: Intel(R) Core(TM) i7-6850K CPU @ 3.60GHz
    * OS: Ubuntu 16.04
    * Algorithm:  GMMReg-Rigid (3D rotation parametrized using quaternion); Gauss transform approximated using k-d tree.
    * C++: Compiled with OpenMP support and -O3 optimization flag.
    * Point cloud downsampling: using voxel\_down\_sample(voxel\_size=0.065) from [Open3D](http://www.open3d.org/docs/tutorial/Basic/pointcloud.html#voxel-downsampling)
    * Multi-scale configuration and optimization solver parameters are specified [here](https://github.com/bing-jian/gmmreg/blob/master/expts/lounge.ini)
    * Note that error in rotation estimation is measured as angle discrepancy in degrees, using a formula described in http://www.boris-belousov.net/2016/12/01/quat-dist/)


* Results on 295 pairs (every 5 frames from the first 300 frames, e.g. registering i-th and (i+5)-th for i from 1 to 295). 
The avg pair-wise pose difference among these 295 pairs is ~4.84 degree.  
The median angle error against the ground truth is ~0.6 degree and the median fps is ~8 with Intel i7-6850K CPU.


Metric| Avg | Min | Max | Median |
--|------|-----|-----|------|
Rotation angle error (in degrees)  | 0.96 | 0.07 | 9.08| 0.60 |
Run time per pair (in milliseconds)| 120.14 | 47.09 | 413.48 | 116.62 |

* Results on 2995 pairs (every 5 frames from the entire 3000 frames, e.g. registering i-th and (i+5)-th for i from 1 to 2995). 
The avg pair-wise pose difference among these 2995 pairs is ~5.43 degree.
The median angle error against the ground truth is ~0.4 degree and the median fps is ~16 fps with Intel i7-6850K CPU.
 
Metric| Avg | Min | Max | Median | 
--|------|-----|-----|------|
Rotation angle error (in degrees)  | 0.65 | 0.01 | 19.49| 0.41 |
Run time per pair (in milliseconds)| 76.18 | 18.27 | 508.25 | 60.06 |

* Note that always downsampling to ~5000 points (instead of downsampling using a fixed voxel size) leads to less mistakes (much smaller max angle error with similar averge/median angle errors) at the cost of running longer time (about twice time as reported above).
