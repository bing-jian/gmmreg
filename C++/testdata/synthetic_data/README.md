# Synthetic warps of the fish and face

Non-rigid test cases with exact ground truth. Each case takes one of the repository's shapes as the model and builds the scene from it:
- it applies a known random smooth warp;
- it then applies one degradation;
- it shuffles the scene's rows.

`C++/tests/synthetic_test.cc` uses these files, and so does `bench_golden` (see [Benchmarking on golden data](../../../docs/building.md#benchmarking-on-golden-data)).

![The four fish cases before and after TPS-KC](synthetic.png)

## Files

| File | Contents |
| --- | --- |
| `<shape>_<kind>_scene.txt` | The scene: the warped, degraded shape, rows shuffled. `<shape>` is `fish` (2D, model `../fish_data/fish_X.txt`, 98 points) or `face` (3D, model `../face_data/face_X.txt`, 392 points). |
| `<shape>_<kind>_truth.txt` | One line per model point: the scene row of its true partner, or `-1` if it was removed. |
| `make_synthetic.py` | Writes the files above (needs numpy; fixed seed). |
| `plot_synthetic.py` | Draws `synthetic.png` by running `gmmreg_demo` with TPS-KC on the fish cases (needs numpy and matplotlib). |

### Sizes and units

Every size is relative to the model's scale *s*: the RMS distance of its points from their centroid. This lets one set of settings suit both shapes.

The test reports RMS error as a percentage of *s*.

## How the scenes are made

**The warp:** an affine map near a rotation, plus a smooth displacement.
- Rotation: up to ±20° (about a random axis for the face).
- Scale: 0.9–1.1 per axis.
- Shear: up to ±0.1.
- Displacement: 4 Gaussian bumps, each 0.5 *s* wide with amplitude standard deviation 0.15 *s* per axis.

After centring, the warp moves points by 0.14–0.36 *s* RMS.

**The degradations:**

| `<kind>` | What is done to the warped points |
| --- | --- |
| `clean` | Nothing. |
| `noise` | Gaussian jitter on every point: standard deviation 0.03 *s* per coordinate. RMS against the noisy partner therefore can't go much below 0.03 *s* · √d, which is 4.2% for the fish and 5.2% for the face. |
| `outliers` | 50% extra points, uniform over the shape's bounding box padded by 10%. |
| `missing` | The 25% of points nearest one random point are removed: a missing part rather than scattered holes. |

## Scores

Each case is scored over the model points that have a partner. There are two scores:
- **RMS error:** the distance from each transformed model point to its partner, as a percentage of *s*.
- **ID accuracy:** the fraction of points whose nearest scene point after registration is their partner.

## Results

Measured 2026-12-19 with the settings of `golden/golden_cases.cc`:
- normalize = 1;
- for the L2 and KC methods, σ = 0.5, 0.1, 0.02 and λ = 0;
- for the EM methods, the face test's EM settings.

The results are identical at 1 and 12 threads. Each cell gives RMS in % of *s*, then ID accuracy in %.

| Case | rigid | tps_l2 | tps_kc | grbf_l2 | grbf_kc | em_tps | em_grbf |
| --- | --- | --- | --- | --- | --- | --- | --- |
| fish clean | 15.7 / 39 | 0.2 / 100 | 0.3 / 100 | 2.4 / 97 | 2.3 / 99 | 1.0 / 100 | 0.4 / 100 |
| fish noise | 16.2 / 44 | 4.7 / 86 | 4.6 / 90 | 5.3 / 90 | 5.5 / 86 | 4.4 / 92 | 3.7 / 96 |
| fish outliers | 12.3 / 32 | 2.0 / 97 | 0.3 / 100 | 4.4 / 87 | 2.8 / 97 | 1.8 / 99 | 3.3 / 97 |
| fish missing | 13.9 / 50 | 16.0 / 70 | 16.5 / 76 | 5.0 / 84 | 13.2 / 58 | 9.0 / 84 | 9.4 / 74 |
| face clean | 18.1 / 32 | 1.2 / 100 | 1.2 / 100 | 7.7 / 91 | 7.4 / 92 | 1.3 / 99 | 3.5 / 99 |
| face noise | 22.5 / 36 | 5.8 / 63 | 5.9 / 66 | 12.1 / 55 | 12.7 / 53 | 4.7 / 68 | 4.8 / 67 |
| face outliers | 13.0 / 59 | 27.7 / 56 | 10.3 / 91 | 20.2 / 76 | 14.3 / 85 | 1.6 / 97 | 29.6 / 44 |
| face missing | 21.1 / 36 | 6.2 / 84 | 8.2 / 91 | 13.6 / 83 | 18.1 / 63 | 13.9 / 78 | 10.8 / 85 |

Findings:
- **Clean scenes:** the TPS methods recover clean warps almost exactly. The GRBF methods are less exact on the face. Their transform is the model plus a sum of Gaussian bumps, with no affine part, so the warp's rotation and scaling have to be approximated by the bumps.
- **Noise:** most methods sit near the noise floor.
- **Outliers:** the kernel-correlation cost (KC), which has the robustness argument of the paper, beats L2 on outliers: TPS-KC scores 10.3% on the face against TPS-L2's 27.7%.
  - EM-TPS, which models outliers explicitly, does best of all at 1.6%.
  - EM-GRBF fails on the face with outliers, at 29.6%.
- **Missing parts:** these are hardest. With nothing to hold it, the model's unmatched part is pulled onto the nearest scene points. In the figure, the fish's tail folds onto its upper fin.

The test checks each method's mean over the 8 cases against these numbers. The margins are 0.5 percentage points of RMS and 3 percentage points of ID accuracy.
