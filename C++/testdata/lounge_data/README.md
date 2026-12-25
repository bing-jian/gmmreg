# Lounge frames for rigid registration tests

Depth frames of the Stanford lounge RGB-D sequence with the true camera poses. Registering a frame to the frame 5 later is a real rigid 3D problem with a known answer: the setting of [`docs/lounge_results.md`](../../../docs/lounge_results.md). `C++/tests/lounge_test.cc` uses the committed subset; `bench_golden`'s `lounge` and `lounge-all` groups use every frame.

## Source and terms

Derived from the lounge sequence of the [Stanford 3D scene data](http://qianyi.info/scenedata.html) (Q.-Y. Zhou and V. Koltun, *Dense Scene Reconstruction with Points of Interest*, SIGGRAPH 2013). The repository keeps it in `data/lounge`: `lounge_trajectory.log` is committed, and the depth images come from `LoungeRGBDImages.zip` (1,836,869,113 bytes, with the 3000 color and 3000 depth images), which Open3D mirrors. From the repository root:

```bash
wget -P data/lounge https://github.com/isl-org/open3d_downloads/releases/download/20220301-data/LoungeRGBDImages.zip
unzip data/lounge/LoungeRGBDImages.zip 'depth/*' -d data/lounge   # only the depth images are used
```

The authors' [Google Drive folder](https://drive.google.com/drive/folders/0B6qjzcYetERgNGdPQUVMTFZXV3M?resourcekey=0-QtQDUkZg4CtVeBu-FsuwPw&usp=sharing), linked from the scene data page, has the images packaged differently, as `lounge_png.zip` (1.68 GB; not compared with the mirror's zip), plus `lounge_trajectory.log` and `lounge.ply`.

## Files

| File | Contents |
| --- | --- |
| `frame_<n>.txt` | Frame `n` as a point cloud: `x y z` in metres, in the camera frame, downsampled on a 0.065 m voxel grid. Committed for the 16 frames of 8 pairs (n, n + 5), n = 1, 401, …, 2801: 824–5127 points each. |
| `poses.txt` | One row per frame: `n`, then the 16 entries (row by row) of its camera-to-world pose. |
| `all/` | The same for all 3000 frames (about 150 MB), written by `make_lounge.py --all`. Not committed. |
| `make_lounge.py` | Writes the files above from `data/lounge` (needs numpy and Pillow). |

A point `p` in frame `a` is at `P_b⁻¹ · P_a · p` in frame `b`.

Each depth image becomes points with the dataset's intrinsics (fx = fy = 525, cx = 319.5, cy = 239.5, depth in millimetres). The voxel grid follows Open3D's `voxel_down_sample`: origin half a voxel below the cloud's minimum, one centroid per occupied voxel. This reproduces `expts/lounge/prepare_data.py`'s frames to within 0.001 mm, without needing Open3D.

## How the test and benchmark use them

The settings are those of `expts/lounge.ini`, which `docs/lounge_results.md` used: no normalization, two levels with σ = 0.1 and 0.05 m, 20 function evaluations each. The rotation error is the angle between the fitted and the true rotation, as in that document. Times are the registration's own (`elapsed_time_in_ms`), without file I/O.

`lounge_test` (measured 2026-12-24): errors of 0.23–1.26° on the 8 pairs, mean 0.52°. It requires each under 2.5° and the mean under 1°.

From `C++/testdata`, after `python3 lounge_data/make_lounge.py --all`:

```bash
../build/bench_golden --groups lounge       # frames 1-300: 295 pairs
../build/bench_golden --groups lounge-all   # all 3000 frames: 2995 pairs
```
