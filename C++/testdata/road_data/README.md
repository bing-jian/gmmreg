# Rigid copies of the CMU road

Rigid 2D test cases with exact ground truth. The model is the repository's road point set, `../cmu_road_data.txt`: 277 points, a long dense line plus scattered clusters. Each case builds the scene from it:
- it rotates the road about its centroid by 30°, 60° or 90° and shifts it;
- it then applies one degradation;
- it shuffles the scene's rows.

`C++/tests/road_test.cc` uses these files, and so does `bench_golden` (see [Benchmarking on golden data](../../../docs/building.md#benchmarking-on-golden-data)). They are for the `rigid` method only. The non-rigid methods fail on them even at 30° (TPS about 36% on clean copies), because the golden non-rigid settings can't follow a large rotation of this long, thin shape.

![Four road cases before and after rigid registration](road.png)

## Files

| File | Contents |
| --- | --- |
| `road_<angle>_<kind>_scene.txt` | The scene: the moved, degraded road, rows shuffled. |
| `road_<angle>_<kind>_truth.txt` | One line per model point: the scene row of its true partner, or `-1` if it was removed. |
| `make_road.py` | Writes the files above (needs numpy; fixed seed). |
| `plot_road.py` | Draws `road.png` by running `gmmreg_demo` with the rigid method on four cases (needs numpy and matplotlib). |
| `study_road.py` | Runs the rigid method on 10 (or `--draws N`) fresh random draws of every degradation at every angle from 15° to 180°, and prints the table below (needs numpy). |

## How the scenes are made

Sizes are relative to the road's scale *s* = 13.4, the RMS distance of its points from their centroid. They match the synthetic fish and face cases ([`synthetic_data`](../synthetic_data/README.md)).

- **Rotation:** 30°, 60° or 90° counter-clockwise about the centroid.
- **Shift:** 0.25 *s* in a random direction.

| `<kind>` | What is done to the moved points |
| --- | --- |
| `clean` | Nothing. |
| `noise` | Gaussian jitter on every point: standard deviation 0.03 *s* per coordinate. A transform that recovered the motion exactly would score 0.03 *s* · √2 = 4.2% against the noisy partners. |
| `outliers` | 50% extra points, uniform over the shape's bounding box padded by 10%. |
| `missing` | The 25% of points nearest one random point are removed. |

## Scores and settings

Each case is scored by the **RMS error** over the model points that have a partner: the distance from each transformed model point to its partner, as a percentage of *s*. `bench_golden` also prints ID accuracy (the fraction whose nearest scene point is their partner), but it means little here: points along the road's main line are 0.7% of *s* apart, closer than the noise.

The road cases use the golden rigid settings of `golden/golden_cases.cc` (`WriteRigidConfig`), the same as the dragon: normalize = 1, four levels with σ = 0.5, 0.2, 0.1, 0.05, and 100 function evaluations each. On the draws below, these did as well as σ = 1, 0.5, 0.2, 0.1, 0.05 up to 90°, and better than the non-rigid schedule (σ = 0.3, 0.2, 0.1, 0.05), which lost most missing-part draws at 90°. A single σ = 1 recovers clean copies up to 105° but leaves 8–17% error with outliers or a missing part.

## Results over many draws

`study_road.py` made 10 fresh draws for each angle and degradation (measured 2026-12-20). Each cell gives the median RMS in % of *s*, the worst draw in brackets, and how many draws came within 10%:

| Rotation | clean | noise | outliers | missing |
| --- | --- | --- | --- | --- |
| 15° | 0.0 [0] (10/10) | 4.2 [4] (10/10) | 0.1 [0] (10/10) | 0.2 [20] (9/10) |
| 30° | 0.0 [0] (10/10) | 4.3 [5] (10/10) | 0.0 [0] (10/10) | 0.9 [25] (8/10) |
| 45° | 0.0 [0] (10/10) | 4.3 [5] (10/10) | 0.0 [0] (10/10) | 0.8 [20] (8/10) |
| 60° | 0.0 [0] (10/10) | 4.2 [4] (10/10) | 0.0 [0] (10/10) | 1.1 [20] (8/10) |
| 75° | 0.0 [0] (10/10) | 4.3 [5] (10/10) | 0.0 [0] (10/10) | 0.4 [21] (8/10) |
| 90° | 0.0 [0] (10/10) | 4.3 [5] (10/10) | 0.0 [0] (10/10) | 0.9 [20] (8/10) |
| 105° | 233.0 [233] (0/10) | 233.1 [234] (0/10) | 0.1 [233] (9/10) | 257.0 [280] (4/10) |
| 120° | 233.0 [233] (0/10) | 233.2 [234] (0/10) | 232.6 [233] (0/10) | 251.8 [269] (2/10) |
| 135° | 233.0 [233] (0/10) | 232.8 [234] (0/10) | 232.7 [233] (0/10) | 252.3 [273] (0/10) |
| 150° | 233.0 [233] (0/10) | 232.8 [234] (0/10) | 232.7 [233] (0/10) | 253.2 [258] (0/10) |
| 165° | 233.0 [233] (0/10) | 232.9 [235] (0/10) | 232.6 [233] (0/10) | 258.4 [280] (0/10) |
| 180° | 233.0 [233] (0/10) | 232.2 [233] (0/10) | 232.6 [233] (0/10) | 254.5 [279] (0/10) |

Findings:
- **Up to 90°, rigid registration recovers the motion.** Clean copies are exact. Outliers barely matter (0.1%). Noise leaves the 4.2% that the noise itself accounts for.
- **From 105°, it turns the road the wrong way round.** The 233% errors are all the same answer: the road rotated by about 180° from the truth. At 105°, 9 of 10 outlier draws and 4 of 10 missing-part draws are still recovered, but no clean or noisy one.
- **A missing part fails 1 or 2 draws in 10 at every angle up to 90°,** with errors near 20%. It depends on which part is removed, not on the angle. When the quarter removed is the dense end of the main line, the model slides about 0.19 *s* along the line, with almost no rotation error (0.3°). That isn't the optimizer stopping early: the cost is lower at the slid position than at the truth at every σ.

## The committed cases

The test checks each committed case against its own limit: the measured RMS plus 0.5 percentage points (0.1 for clean, 0.3 for outliers). The numbers below were measured 2026-12-20.

| Rotation | clean | noise | outliers | missing |
| --- | --- | --- | --- | --- |
| 30° | 0.00 | 4.31 | 0.05 | 1.12 |
| 60° | 0.00 | 4.28 | 0.07 | 19.65 |
| 90° | 0.00 | 4.18 | 0.05 | 19.65 |

In both the 60° and the 90° missing cases the removed quarter is the dense end of the main line (the first 69 model points), so both record the slide described above.

The test also rotates the clean road by 90°, 120° and 180°. It checks that 90° is recovered and that 120° and 180° are not, which pins the capture range. If a change makes those pass, update this README and the test.
