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
- for the L2 and KC methods, four levels with σ = 0.3, 0.2, 0.1, 0.05 (the schedule of `data/fish_partial.ini`);
- a bending penalty of λ = 0.001 for TPS, and none for GRBF;
- for the EM methods, the EM settings of `data/face.ini`.

Each choice below was measured on the same 10 random draws of every case: 80 draws in all, 10 for each shape and degradation. A change counts as better or worse when it moves the RMS by more than 0.5 percentage points. "Median" is over all 80 draws, in % of *s*.

### σ schedule

The golden cases first used σ = 0.5, 0.1, 0.02 over three levels, with λ = 0. Changing to σ = 0.3, 0.2, 0.1, 0.05, still with λ = 0:

| Method | Better | Worse | Median |
| --- | --- | --- | --- |
| TPS-L2 | 41 | 15 | 5.8 → 4.5 |
| TPS-KC | 43 | 12 | 5.6 → 4.0 |
| GRBF-L2 | 65 | 9 | 8.6 → 5.5 |
| GRBF-KC | 66 | 6 | 8.6 → 5.7 |

The exception is GRBF on the face with a missing part, which gets worse.

### Bending penalty λ

TPS, with the same λ at every level:

| λ | 0 | 0.0001 | 0.0003 | **0.001** | 0.003 | 0.01 | 0.1 | 1 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| TPS-L2, median | 4.5 | 4.3 | 4.3 | **2.0** | 1.0 | 3.7 | 10.9 | 14.3 |
| TPS-KC, median | 4.0 | 3.8 | 3.3 | **1.8** | 1.2 | 4.3 | 12.4 | 12.8 |
| TPS-L2, face with outliers | 34.6 | 24.6 | 18.1 | **0.9** | 1.0 | 3.0 | 14.6 | 16.4 |
| TPS-L2, face with a missing part | 14.5 | 10.2 | 6.5 | **2.1** | 0.9 | 4.1 | 14.8 | 16.9 |
| TPS-L2, clean face | 0.1 | 0.1 | 0.1 | **0.2** | 0.6 | 5.7 | 16.5 | 18.2 |

- **A small penalty stops TPS from bending toward clutter.** Without it, TPS-L2 inflates the face toward the outliers. The penalty costs little on clean scenes (0.1% → 0.2%).
- **Why 0.001 rather than 0.003:** 0.003 has slightly lower medians, but it costs more on the clean and noisy face. On NeuroPAL's 20 worm pairs, it lowers TPS-L2's ID accuracy to 41.1%, against 44.7% for 0.001. NeuroPAL's within-worm warps improve with either value: TPS-L2 goes from 1.19 to 0.96 µm (0.001) or 0.84 µm (0.003).
- **Above 0.01, the penalty stops TPS from following the real warp.**

GRBF is better without a penalty. GRBF-L2's median goes 5.5, 5.8, 6.2, 12.8, 28.7 for λ = 0, 0.0001, 0.001, 0.01, 0.1. TPS's penalty applies only to its non-affine part. GRBF has no affine part, so its penalty applies to the whole displacement, including the warp's rotation and scaling, and pulls the result toward no motion.

### Control points

The repository's configs use grids of control points: 5 per axis over the model's bounding box, `fish_ctrl_pts.txt` (25 points) and `face_ctrl_pts.txt` (125). The golden cases use the model's own points instead (98 and 392).

With every other setting as above, here is how the grid compares with model points, over the 80 draws, along with the median time per run (single thread, `gmmreg_demo`'s own init and registration times):

| Method | Grid better | Grid worse | Fish time (ms), model → grid | Face time (ms), model → grid |
| --- | --- | --- | --- | --- |
| TPS-L2 | 12 | 30 | 110 → 63 | 2,297 → 1,073 |
| TPS-KC | 12 | 32 | 110 → 60 | 2,301 → 1,059 |
| GRBF-L2 | 9 | 48 | 76 → 56 | 1,440 → 984 |
| GRBF-KC | 7 | 50 | 76 → 58 | 1,444 → 994 |
| EM-TPS | 16 | 34 | 28 → 24 | 712 → 397 |
| EM-GRBF | 18 | 14 | 95 → 22 | 4,423 → 595 |

- **Accuracy:** the grid has fewer degrees of freedom, so it is less exact everywhere. TPS on clean scenes goes from 0.1–0.2% to 0.6–0.8%. GRBF is clearly worse.
  - Without a penalty, the grid does make TPS-L2 more robust (face with outliers 34.6% → 14.4%), but λ = 0.001 does better.
  - The grid's one large win is EM-TPS on the face with outliers: 11.5% → 2.1%.
- **Time:** the grid saves 2× for TPS and 1.3–1.5× for GRBF. Each evaluation is mostly the Gauss transform over all model points, which the grid doesn't change.
  - EM-GRBF gains 4–7×, because it solves a dense system the size of the control-point set at every iteration.
  - For EM-GRBF, then, the grid is much faster at about the same accuracy.

### The repository's own configs

`data/fish_partial.ini` adds a bending penalty (λ = 0.1, 0.02, 0.01, 0.02) to the fish grid, and β = 3 for GRBF.
- With these warps, the penalty and the grid together raise TPS's error on clean fish to 5–6%; either one alone gives about 0.5%.
- GRBF with β = 3 scores 25–40% on every fish case.

`data/face.ini`, which the face regression tests use, sets `level = 2`. Only its first two σ values run: 0.5 for 10 evaluations, then 0.1 for 100. It also uses the face grid. On the face draws:
- TPS on clean scenes reaches 1.5%, and GRBF 12%.
- On the missing part it beats the λ = 0 settings (TPS 9–10%, worst draw 20–22%); the short, coarse run seems to act as regularization. TPS with λ = 0.001 does better still (2.1–2.9%, worst draw 12%).

## Results over many draws

Each committed case is one random draw, and one draw can be lucky or unlucky. `study_draws.py` makes 10 fresh draws of every case and runs every method on them with the settings above. The findings below come from that script, measured 2026-12-20.

Each cell gives:
- the median RMS, in % of *s*;
- in brackets, the worst draw;
- after the slash, the median ID accuracy in %.

| Case | rigid | tps_l2 | tps_kc | grbf_l2 | grbf_kc | em_tps | em_grbf |
| --- | --- | --- | --- | --- | --- | --- | --- |
| fish clean | 11.4 [16] / 63 | 0.1 [0] / 100 | 0.1 [0] / 100 | 1.5 [2] / 99 | 1.5 [2] / 99 | 1.6 [3] / 100 | 0.5 [1] / 100 |
| fish noise | 12.4 [15] / 49 | 4.1 [5] / 91 | 4.0 [4] / 90 | 4.7 [6] / 89 | 4.8 [6] / 89 | 4.6 [5] / 90 | 4.0 [4] / 93 |
| fish outliers | 11.1 [19] / 60 | 0.6 [9] / 100 | 0.4 [4] / 100 | 1.4 [2] / 99 | 1.3 [2] / 99 | 2.5 [9] / 96 | 4.4 [14] / 92 |
| fish missing | 10.1 [53] / 71 | 16.6 [47] / 77 | 16.6 [47] / 77 | 8.4 [32] / 80 | 11.2 [34] / 80 | 16.7 [38] / 71 | 16.7 [41] / 74 |
| face clean | 16.3 [27] / 43 | 0.2 [1] / 100 | 0.2 [1] / 100 | 3.2 [8] / 97 | 3.1 [8] / 96 | 1.2 [2] / 98 | 6.2 [9] / 97 |
| face noise | 17.1 [29] / 34 | 4.7 [5] / 71 | 4.8 [6] / 70 | 6.6 [10] / 67 | 6.1 [12] / 68 | 4.8 [5] / 71 | 8.8 [11] / 69 |
| face outliers | 16.3 [27] / 38 | 0.9 [13] / 99 | 0.5 [1] / 100 | 17.0 [19] / 86 | 9.2 [15] / 93 | 11.5 [15] / 83 | 32.5 [40] / 45 |
| face missing | 17.6 [24] / 49 | 2.1 [12] / 94 | 2.9 [12] / 93 | 38.1 [51] / 80 | 31.6 [57] / 70 | 9.8 [31] / 71 | 12.7 [30] / 77 |

Findings:
- **TPS is the most accurate method here,** with its small bending penalty:
  - 0.1–0.2% on clean warps;
  - 0.4–0.9% with outliers;
  - 2–3% on the face with a missing part.
- **GRBF is less exact on clean warps,** about 3% on the face. Its transform is the model plus a sum of Gaussian bumps, with no affine part, so the warp's rotation and scaling have to be approximated by the bumps.
- **Noise:** a transform that recovered the warp exactly would score 4.2% (fish) and 5.2% (face) against the noisy points. The TPS methods reach that on the fish. On the face they go a little below it (4.7%), by partly following the noise.
- **L2 vs KC with outliers:** the result depends on the settings.
  - The L2 cost compares two densities of equal mass, so the model must also account for the outliers' third of the scene. Spreading the model out lowers the cost.
  - KC is the same distance with the model's weight left free (the minimum over α of ∫(αf − g)²), so it can leave the outliers unexplained.
  - Without a bending penalty, this makes TPS-L2 fail on the face with outliers (34.6%, against TPS-KC's 0.3%). With λ = 0.001 the penalty blocks the spreading, and both do well (0.9% and 0.5%).
  - GRBF, which has no penalty, still shows it: GRBF-L2 17.0% against GRBF-KC 9.2%, with KC better on all 10 draws.
- **EM:** EM-TPS, which models outliers explicitly, scores 11.5% on the face with outliers (2.1% with the grid of control points; see above). EM-GRBF fails there, at 32.5%.
- **Missing parts:** these are hardest. The fish's missing part stays hard for every method (medians 8–17%, worst draws 32–53%). With nothing to hold it, the model's unmatched part is pulled onto the nearest scene points. In the figure, the fish's tail folds onto its upper fin.

## The committed cases

The test checks each method's mean over the 8 committed cases. These are the numbers it was set from, with the settings above, measured 2026-12-20 and identical at 1 and 12 threads. The margins are 0.5 percentage points of RMS and 3 points of ID accuracy.

| Case | rigid | tps_l2 | tps_kc | grbf_l2 | grbf_kc | em_tps | em_grbf |
| --- | --- | --- | --- | --- | --- | --- | --- |
| fish clean | 14.5 / 40 | 0.2 / 100 | 0.2 / 100 | 1.2 / 99 | 1.2 / 99 | 1.0 / 100 | 0.4 / 100 |
| fish noise | 16.7 / 43 | 3.3 / 100 | 3.3 / 100 | 4.4 / 90 | 4.5 / 90 | 4.4 / 92 | 3.7 / 96 |
| fish outliers | 15.1 / 22 | 0.7 / 100 | 0.6 / 100 | 1.6 / 98 | 1.7 / 98 | 1.8 / 99 | 3.3 / 97 |
| fish missing | 15.0 / 49 | 6.7 / 85 | 7.3 / 81 | 4.4 / 91 | 4.4 / 91 | 9.0 / 84 | 9.4 / 74 |
| face clean | 17.2 / 32 | 1.8 / 100 | 1.8 / 100 | 8.5 / 94 | 9.2 / 94 | 1.3 / 99 | 3.5 / 99 |
| face noise | 24.0 / 30 | 4.5 / 69 | 4.7 / 68 | 10.6 / 61 | 12.3 / 60 | 4.7 / 68 | 4.8 / 67 |
| face outliers | 12.3 / 61 | 0.7 / 100 | 0.4 / 100 | 12.6 / 90 | 7.6 / 94 | 1.6 / 97 | 29.6 / 44 |
| face missing | 20.9 / 36 | 2.4 / 95 | 2.5 / 95 | 33.6 / 82 | 32.7 / 85 | 13.9 / 78 | 10.8 / 85 |

Some committed cases are far from their medians above. EM-TPS on the face with outliers scores 1.6% here but has a median of 11.5%. TPS on the clean face scores 1.8% here against a median of 0.2%. So these cases detect changes in behaviour; read the medians above for how well a method does.
