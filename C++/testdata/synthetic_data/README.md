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
| `study_draws.py` | Runs every method on 10 (or `--draws N`) fresh random draws of every case with `gmmreg_demo`, and prints the medians below (needs numpy). Took 30 minutes with `--jobs 10`, starting a Docker container per run. |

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
| `noise` | Gaussian jitter on every point: standard deviation 0.03 *s* per coordinate. A transform that recovered the warp exactly would score 0.03 *s* · √d against the noisy partners: 4.2% for the fish and 5.2% for the face. |
| `outliers` | 50% extra points, uniform over the shape's bounding box padded by 10%. |
| `missing` | The 25% of points nearest one random point are removed: a missing part rather than scattered holes. |

## Scores

Each case is scored over the model points that have a partner. There are two scores:
- **RMS error:** the distance from each transformed model point to its partner, as a percentage of *s*.
- **ID accuracy:** the fraction of points whose nearest scene point after registration is their partner.

## Settings

All golden non-rigid cases use the settings of `golden/golden_cases.cc`:
- normalize = 1, and the model's own points as control points;
- for the L2 and KC methods, four levels with σ = 0.3, 0.2, 0.1, 0.05 (the schedule of `data/fish_partial.ini`) and no bending penalty (λ = 0);
- for the EM methods, the face test's EM settings.

The golden cases first used the face test's schedule, σ = 0.5, 0.1, 0.02. Over the draws below, the 0.3 schedule gives lower RMS in most cases:

| Method | Better, of 80 draws | Worse, of 80 draws | Median over all 80 draws |
| --- | --- | --- | --- |
| TPS-L2 | 41 | 15 | 5.8 → 4.5 |
| TPS-KC | 43 | 12 | 5.6 → 4.0 |
| GRBF-L2 | 65 | 9 | 8.6 → 5.5 |
| GRBF-KC | 66 | 6 | 8.6 → 5.7 |

Here "better" and "worse" mean by more than 0.5 percentage points. The 80 draws are 10 for each shape and degradation. The exception is GRBF on the face with a missing part, which is worse with the 0.3 schedule.

The data's own config, `fish_partial.ini`, also sets a bending penalty with a grid of control points (`fish_ctrl_pts.txt`), and β = 3 for GRBF. With these warps, the penalty and the grid together raise TPS's error on clean fish to 5–6%; either one alone gives about 0.5%. With those settings, GRBF scores 25–40% on every fish case.

## Results over many draws

Each committed case is one random draw, and one draw can be lucky or unlucky. `study_draws.py` makes 10 fresh draws of every case and runs every method on them. The findings below come from that script, measured 2026-12-20.

Each cell gives:
- the median RMS, in % of *s*;
- in brackets, the worst draw;
- after the slash, the median ID accuracy in %.

| Case | rigid | tps_l2 | tps_kc | grbf_l2 | grbf_kc | em_tps | em_grbf |
| --- | --- | --- | --- | --- | --- | --- | --- |
| fish clean | 11.4 [16] / 63 | 0.1 [0] / 100 | 0.1 [0] / 100 | 1.5 [2] / 99 | 1.5 [2] / 99 | 1.6 [3] / 100 | 0.5 [1] / 100 |
| fish noise | 12.4 [15] / 49 | 4.2 [5] / 89 | 4.2 [5] / 89 | 4.7 [6] / 89 | 4.8 [6] / 89 | 4.6 [5] / 90 | 4.0 [4] / 93 |
| fish outliers | 11.1 [19] / 60 | 2.0 [11] / 98 | 0.6 [5] / 99 | 1.4 [2] / 99 | 1.3 [2] / 99 | 2.5 [9] / 96 | 4.4 [14] / 92 |
| fish missing | 10.1 [53] / 71 | 21.3 [50] / 71 | 22.0 [49] / 72 | 8.4 [32] / 80 | 11.2 [34] / 80 | 16.7 [38] / 71 | 16.7 [41] / 74 |
| face clean | 16.3 [27] / 43 | 0.1 [0] / 100 | 0.1 [0] / 100 | 3.2 [8] / 97 | 3.1 [8] / 96 | 1.2 [2] / 98 | 6.2 [9] / 97 |
| face noise | 17.1 [29] / 34 | 4.5 [5] / 70 | 4.5 [5] / 70 | 6.6 [10] / 67 | 6.1 [12] / 68 | 4.8 [5] / 71 | 8.8 [11] / 69 |
| face outliers | 16.3 [27] / 38 | 34.6 [71] / 46 | 0.3 [18] / 100 | 17.0 [19] / 86 | 9.2 [15] / 93 | 11.5 [15] / 83 | 32.5 [40] / 45 |
| face missing | 17.6 [24] / 49 | 14.5 [55] / 80 | 13.3 [56] / 79 | 38.1 [51] / 80 | 31.6 [57] / 70 | 9.8 [31] / 71 | 12.7 [30] / 77 |

Findings:
- **Clean warps:** TPS recovers them almost exactly (0.1%). GRBF is less exact (1.5% on the fish, about 3% on the face). Its transform is the model plus a sum of Gaussian bumps, with no affine part, so the warp's rotation and scaling have to be approximated by the bumps.
- **Noise:** a transform that recovered the warp exactly would score 4.2% (fish) and 5.2% (face) against the noisy points. The TPS methods reach that on the fish. On the face they go a little below it (4.5%), by partly following the noise.
- **Outliers on the face:** KC is far more robust than L2, on all 10 draws for both TPS and GRBF. TPS-KC scores 0.3% against TPS-L2's 34.6%, and GRBF-KC 9.2% against GRBF-L2's 17.0%.
  - The L2 cost compares two densities of equal mass, so the model must also account for the outliers' third of the scene. Spreading the model out lowers the cost.
  - KC is the same distance with the model's weight left free (the minimum over α of ∫(αf − g)²), so it can leave the outliers unexplained.
  - EM-TPS, which models outliers explicitly, reaches 11.5%. EM-GRBF fails, at 32.5%.
- **Outliers on the fish:** all non-rigid methods do well (0.6–4.4%), and L2 and KC are about equal. Under the face test's schedule, TPS-L2 did much worse than TPS-KC on the fish (median 5.9% vs 0.8%, worst draw 45%). Starting at σ = 0.3 is enough for the fish, but not for the face.
- **Missing parts:** these are hardest for every method, with medians of 8–38% and worst draws of 30–57%. With nothing to hold it, the model's unmatched part is pulled onto the nearest scene points. In the figure, the fish's tail folds onto its upper fin.

## The committed cases

The test checks each method's mean over the 8 committed cases. These are the numbers it was set from, with the settings above, measured 2026-12-20 and identical at 1 and 12 threads. The margins are 0.5 percentage points of RMS and 3 points of ID accuracy.

| Case | rigid | tps_l2 | tps_kc | grbf_l2 | grbf_kc | em_tps | em_grbf |
| --- | --- | --- | --- | --- | --- | --- | --- |
| fish clean | 14.5 / 40 | 0.2 / 100 | 0.2 / 100 | 1.2 / 99 | 1.2 / 99 | 1.0 / 100 | 0.4 / 100 |
| fish noise | 16.7 / 43 | 3.4 / 99 | 3.4 / 99 | 4.4 / 90 | 4.5 / 90 | 4.4 / 92 | 3.7 / 96 |
| fish outliers | 15.1 / 22 | 0.7 / 99 | 0.7 / 100 | 1.6 / 98 | 1.7 / 98 | 1.8 / 99 | 3.3 / 97 |
| fish missing | 15.0 / 49 | 17.1 / 74 | 17.1 / 74 | 4.4 / 91 | 4.4 / 91 | 9.0 / 84 | 9.4 / 74 |
| face clean | 17.2 / 32 | 0.1 / 100 | 0.1 / 100 | 8.5 / 94 | 9.2 / 94 | 1.3 / 99 | 3.5 / 99 |
| face noise | 24.0 / 30 | 4.3 / 70 | 4.2 / 70 | 10.6 / 61 | 12.3 / 60 | 4.7 / 68 | 4.8 / 67 |
| face outliers | 12.3 / 61 | 34.0 / 53 | 0.2 / 100 | 12.6 / 90 | 7.6 / 94 | 1.6 / 97 | 29.6 / 44 |
| face missing | 20.9 / 36 | 28.0 / 80 | 27.9 / 80 | 33.6 / 82 | 32.7 / 85 | 13.9 / 78 | 10.8 / 85 |

Some committed cases are far from their medians above. EM-TPS on the face with outliers scores 1.6% here but has a median of 11.5%. The TPS methods on the face with a missing part score 28% here against medians of 13–15%. So these cases detect changes in behaviour; read the medians above for how well a method does.
