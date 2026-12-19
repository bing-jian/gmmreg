# GMMReg-Rigid on the Stanford lounge dataset

Results of pairwise rigid registration on depth frames of the [Stanford lounge dataset](http://qianyi.info/scenedata.html), measured with an earlier version of the code (test environment below). They are kept as a record and have not been rerun since; the Gauss transform, rigid normalization and thread handling have changed since then (see [`implementation_notes.md`](implementation_notes.md)). To rerun the experiment, see [`expts/README.md`](../expts/README.md#experiment-2--stanford-lounge).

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
