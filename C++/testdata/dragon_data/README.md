# Dragon scans for rigid registration tests

Fifteen range scans of the Stanford dragon on a turntable, 24° apart, downsampled, with each scan's true pose. Registering one scan to another is a real rigid 3D problem with partial overlap and a known answer. `C++/tests/dragon_test.cc` uses these files. It's the setting of the paper's dragon experiment (TPAMI 2011, Table 2).

## Source and terms

Derived from the "dragon stand" range data of the [Stanford 3D Scanning Repository](http://graphics.stanford.edu/data/3Dscanrep/), Stanford University Computer Graphics Laboratory. The full scans are in `data/dragon_stand/`. The dataset first appeared in:

- Curless B., Levoy M. *A Volumetric Method for Building Complex Models from Range Images.* SIGGRAPH 1996.

The repository allows use for research and free redistribution, with acknowledgement of the source. It also asks that the dragon not be animated or morphed, so these files are used only for rigid registration. Non-rigid tests use other data.

## Files

| File | Contents |
| --- | --- |
| `view_<deg>.txt` | Scan `<deg>` (0, 24, …, 336), downsampled on a 5 mm voxel grid (each occupied voxel's centroid): `x y z` in metres, in the scan's own frame. 631–1593 points; the dragon is about 205 × 145 × 72 mm. |
| `poses.txt` | One row per scan: `<deg>`, then the 16 entries (row by row) of the 4×4 matrix taking world coordinates into that scan's frame. |
| `make_dragon_data.py` | Writes the files above from `data/dragon_stand/` (needs numpy). |

A point `p` in view `a`'s frame is at `T_b · T_a⁻¹ · p` in view `b`'s frame. Under that transform, views 0 and 24 meet with a median gap of 0.5 mm at full resolution.

## How the test uses them

For a separation of 24°, 48° or 72°, each of the 15 views is registered to the view that far round the turntable. The settings are `normalize = 1` and four levels with σ = 0.5, 0.2, 0.1, 0.05. A case succeeds if the rotation error is below 16.22°, the paper's criterion (cos(error/2) > 0.99). The rotation is fitted from the model to the transformed model, so the test doesn't depend on how parameters are stored.

Results measured 2026-12-19, identical at 1 and 12 threads:

| Separation | Succeeded | Error of successes | Test requires |
| --- | --- | --- | --- |
| 24° | 15/15 | all within 1.1° (mean 0.37°) | 15/15, each under 2° |
| 48° | 10/15 | within 1.4° (mean 0.45°) | at least 9, each under 2.5° |
| 72° | 7/15 | within 1° except one at 11.3° | at least 6 |
| 96° | 0/15 | | not tested |

Failures are far off (18–180°), so successes and failures are easy to tell apart. These counts are consistent with the full experiment in `expts/dragon`, which runs both directions of each pair with two σ levels. The four levels used here make successful runs more precise: at 24° the median error is 0.2°, against 1.7° with two levels.
