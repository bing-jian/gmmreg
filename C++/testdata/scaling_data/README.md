# Large synthetic cases for timing

Benchmark-tier cases: one 3D registration problem sampled at 1,000, 5,000 and 20,000 points, to see how each method's time grows with the number of points. They are not part of ctest, and the files are not committed: `make_scaling.py` writes them in a few seconds.

```bash
cd C++/testdata
python3 scaling_data/make_scaling.py          # or --sizes 1000,5000
OMP_NUM_THREADS=12 ../build/bench_golden --groups scaling
```

## The cases

- **Shape:** a closed surface, a sphere whose radius has 12 smooth random bumps, sampled at N nearly even points (a Fibonacci spiral).
- **Warp:** the recipe of [`synthetic_data`](../synthetic_data/README.md): an affine map near a rotation (up to ±20°, scale 0.9–1.1, shear up to 0.1) plus 4 Gaussian bumps. It is defined on the continuous surface, so every N gets the same warp; before registration the error is 19.9% of scale at every size.
- **Scene:** the warped model, rows shuffled. No noise, outliers or missing parts: these cases measure cost, and the [golden cases](../synthetic_data/README.md) measure robustness.
- **Control points:** a 5 × 5 × 5 grid over the model's bounding box (125 points) for every N, so the transform has the same number of parameters at every size. The golden cases use the model's own points instead, which at 20,000 points would need 20,000 × 20,000 kernel matrices (3.2 GB each).
- **Settings:** otherwise those of the golden non-rigid cases (`golden/golden_cases.cc`): σ = 0.3, 0.2, 0.1, 0.05, λ = 0.001 for TPS, and the EM settings of `data/face.ini`.

| File | Contents |
| --- | --- |
| `blob_<N>_model.txt` | The model: the bumpy sphere, N points. |
| `blob_<N>_scene.txt` | The scene: the warped model, rows shuffled. |
| `blob_<N>_truth.txt` | One line per model point: the scene row of its partner. |
| `blob_<N>_normals.txt` | One line per scene point: the unit normal of the warped surface there. |
| `blob_<N>_ctrl.txt` | The 125 control points. |

## Scores

Two errors, both as a percentage of the model's scale *s*, over all model points:
- **RMS:** the distance from each transformed model point to its partner, as in the golden cases.
- **Off-surface RMS:** only the part of that error along the scene's surface normal at the partner. It ignores sliding along the surface.

The two differ once the surface is sampled more finely than the smallest σ. At 1,000 points, neighbours are 0.11 *s* apart, wider than the last σ (0.05 *s*), so the cost still sees individual points and matches them one to one. At 5,000 points (0.05 *s* apart) and 20,000 (0.025 *s*), the Gaussians blur the points into a continuous surface. The model then fits the surface but can slide along it at almost no cost, and RMS counts the slide as error. The off-surface RMS measures what the cost can actually determine.

## Results

Measured 2026-12-20 with `OMP_NUM_THREADS=12`. Times are medians of 3 runs at 1,000 and 5,000 points and single runs at 20,000, except the EM rows, which are single runs throughout. Each cell is RMS / off-surface RMS / time:

| Method | 1,000 points | 5,000 points | 20,000 points |
| --- | --- | --- | --- |
| rigid | 15.2 / 6.5 / 0.03 s | 13.4 / 6.6 / 0.38 s | 13.4 / 6.6 / 3.7 s |
| tps_l2 | 0.6 / 0.3 / 0.58 s | 5.4 / 0.7 / 5.1 s | 5.6 / 0.7 / 67 s |
| tps_kc | 0.6 / 0.3 / 0.61 s | 5.4 / 0.7 / 5.1 s | 5.6 / 0.7 / 69 s |
| grbf_l2 | 1.1 / 0.6 / 0.79 s | 5.7 / 0.5 / 9.3 s | 5.8 / 0.5 / 112 s |
| grbf_kc | 1.1 / 0.6 / 0.79 s | 5.5 / 0.5 / 9.1 s | 5.7 / 0.5 / 112 s |
| em_tps | 12.4 / 1.3 / 0.28 s | 13.8 / 1.4 / 5.1 s | 14.5 / 1.5 / 80 s |
| em_grbf | 14.2 / 1.4 / 1.3 s | 14.4 / 1.5 / 9.6 s | 14.7 / 1.6 / 118 s |

Findings:
- **TPS and GRBF grow roughly as the number of points squared,** 10–15× for each 4–5× more points. Their two Gauss transforms (model to model, model to scene) skip pairs more than about 3σ apart, but with the normalized shape's radius near 1, a 3σ ball at the coarse levels (σ = 0.3, 0.2) covers a large part of the shape, so those levels still cost nearly all pairs. At 20,000 points a registration takes 1–2 minutes on 12 threads.
- **The TPS and GRBF rows were measured on 2026-12-21,** after two changes: the k-d tree transform no longer allocates room for all n neighbors on every query, and both terms use the hash grid that rigid uses wherever `UseHashGrid` expects it to be faster than the k-d tree, with the scene grid built once per σ and the model's grid rebuilt by a counting sort at each evaluation (a k-d tree was rebuilt before). Against the code before that change, run the same day: TPS 0.86 → 0.58 s, 8.3 → 5.1 s and 123 → 67 s at 1,000, 5,000 and 20,000 points; GRBF 0.98 → 0.79 s, 12.9 → 9.3 s and 187 → 112 s. GRBF-L2's RMS moved (5.4 → 5.7 at 5,000 points, 6.8 → 5.8 at 20,000) because the sums are added in another order and the optimizer takes another path; the off-surface RMS did not.
- **Rigid is much cheaper** (0.03 s → 3.7 s): it has one Gauss transform per evaluation (model to scene, with a fixed scene tree or hash grid) and converges in about 40 evaluations over the four levels, against about 500 for TPS (5,000 points).
- **The EM methods:** the EM rows were measured after the E step was changed to keep only the row sums of P and P × scene, computed in parallel, and EM-TPS's setup to avoid model × model matrices. Before that change, EM stored the dense model × scene matrix P and computed it on one thread: EM-TPS took 95 s and EM-GRBF 55 s at 5,000 points, and at 20,000 points EM-GRBF took 17 minutes and 3 GB while EM-TPS was still running after 17 minutes at 9 GB.
- **Accuracy:** all non-rigid methods put the model within 0.5–0.7% of *s* of the scene's surface at 5,000 points and above. The RMS to the true partners grows to 5–7% because of sliding along the surface (see Scores above), and 5,000 and 20,000 points give the same answer.
- **EM slides even at 1,000 points:** 12–14% RMS, but within 1.3–1.4% of the surface. With these settings EM finds the surface but not the correspondence along it.

Further speedups of the Gauss transform (a faster `exp`, single precision) should be measured against these numbers.
