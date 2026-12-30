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
| rigid | 15.2 / 6.5 / 0.01 s | 13.4 / 6.6 / 0.11 s | 13.4 / 6.6 / 1.5 s |
| tps_l2 | 0.6 / 0.3 / 0.49 s | 5.3 / 0.7 / 2.8 s | 5.6 / 0.7 / 31 s |
| tps_kc | 0.6 / 0.3 / 0.48 s | 5.4 / 0.7 / 2.7 s | 5.6 / 0.7 / 32 s |
| grbf_l2 | 1.1 / 0.6 / 0.61 s | 5.9 / 0.5 / 5.4 s | 5.5 / 0.5 / 60 s |
| grbf_kc | 1.2 / 0.6 / 0.61 s | 5.8 / 0.5 / 5.4 s | 5.9 / 0.5 / 60 s |
| em_tps | 12.4 / 1.3 / 0.28 s | 13.8 / 1.4 / 5.1 s | 14.5 / 1.5 / 80 s |
| em_grbf | 14.2 / 1.4 / 1.3 s | 14.4 / 1.5 / 9.6 s | 14.7 / 1.6 / 118 s |

Findings:
- **TPS and GRBF grow roughly as the number of points squared,** 6–11× for each 4–5× more points. Their two Gauss transforms (model to model, model to scene) skip pairs more than about 3σ apart, but with the normalized shape's radius near 1, a 3σ ball at the coarse levels (σ = 0.3, 0.2) covers a large part of the shape, so those levels still cost nearly all pairs. At 20,000 points a registration takes 30–60 s on 12 threads.
- **The rigid, TPS and GRBF rows were measured on 2026-12-21,** after three changes to the Gauss transforms. First, the k-d tree transform stopped allocating room for all n neighbors on every query. Second, TPS and GRBF moved both their terms to the hash grid that rigid uses, wherever `UseHashGrid` expects it to be faster than the k-d tree; the scene grid is built once per σ and the model's grid is rebuilt by a counting sort at each evaluation. Third, on CPUs with AVX2 and FMA, the hash grid's inner loop runs as a vectorized kernel with an inlined `exp` (`gmmreg/utils/grid_kernel.h`). Against the code before all three, at 1,000, 5,000 and 20,000 points: TPS-L2 0.86 → 0.49 s, 8.3 → 2.8 s, 123 → 31 s; GRBF-L2 0.98 → 0.61 s, 12.9 → 5.4 s, 187 → 60 s. The kernel alone, measured against the code with the first two changes on the same day, takes TPS-L2 from 69 to 31 s, GRBF-L2 from 111 to 60 s, and rigid from 3.5 to 1.5 s at 20,000 points. Each change alters the order of summation, so the optimizer takes a slightly different path: GRBF's RMS to the true partners moved by up to 1.3 points, while the off-surface RMS did not.
- **Rigid is much cheaper** (0.01 s → 1.5 s): it has one Gauss transform per evaluation (model to scene, with a fixed scene tree or hash grid) and converges in about 40 evaluations over the four levels, against about 500 for TPS (5,000 points).
- **The EM methods:** the EM rows were measured after the E step was changed to keep only the row sums of P and P × scene, computed in parallel, and EM-TPS's setup to avoid model × model matrices. Before that change, EM stored the dense model × scene matrix P and computed it on one thread: EM-TPS took 95 s and EM-GRBF 55 s at 5,000 points, and at 20,000 points EM-GRBF took 17 minutes and 3 GB while EM-TPS was still running after 17 minutes at 9 GB.
- **Accuracy:** all non-rigid methods put the model within 0.5–0.7% of *s* of the scene's surface at 5,000 points and above. The RMS to the true partners grows to 5–7% because of sliding along the surface (see Scores above), and 5,000 and 20,000 points give the same answer.
- **EM slides even at 1,000 points:** 12–14% RMS, but within 1.3–1.4% of the surface. With these settings EM finds the surface but not the correspondence along it.

### Single precision

With `single_precision = 1` in `[GMMREG_OPT]` (`bench_golden --single_precision`), the hash grid sums in single precision at every level but the last, on CPUs with AVX2 and FMA. Measured 2026-12-21 with `OMP_NUM_THREADS=12`, single runs, against the default (double) in the same session:

| Method | 5,000 points | 20,000 points |
| --- | --- | --- |
| rigid | 0.12 → 0.06 s | 1.6 → 0.76 s |
| tps_l2 | 2.7 → 1.6 s | 31 → 17 s |
| tps_kc | 3.0 → 1.8 s | 33 → 18 s |
| grbf_l2 | 6.2 → 4.4 s | 62 → 42 s |
| grbf_kc | 5.8 → 4.3 s | 63 → 43 s |

- **Where the gain comes from:** an evaluation costs the most at the coarse levels (σ = 0.3, 0.2), where the 3σ ball covers much of the shape. There the float kernel is about 2.5× faster than the double one (8 lanes instead of 4; one Gauss transform of 20,000 × 20,000 points at σ = 0.3 takes 32 ms instead of 80 ms on 12 threads). At the last level (σ = 0.05) under 1% of pairs are within the cutoff, so the k-d tree is used, in double either way.
- **Accuracy:** off-surface RMS is unchanged (0.44–0.73%), and RMS to the true partners moves by up to 0.74 points, as from any small perturbation. Per evaluation at 20,000 points, the float sums differ from the double ones by under 5e-8 (cost) and 3e-6 (gradient) relative.
- **Why it is off by default:** on the small fish and face cases, whose levels stop at 10–100 evaluations, the perturbation sends the optimizer down a different path: their outputs move by up to 7e-3 (fish) and 2.6e-2 (face), more than the regression tests allow, with accuracy better on some methods and worse on others. On the synthetic golden cases, single precision meets the same thresholds (`SyntheticSinglePrecisionTest`).

### GPU

With `gpu = 1` in `[GMMREG_OPT]` (`bench_golden --gpu`), in a build configured with `-DGMMREG_USE_CUDA=ON` (see [`docs/building.md`](../../../docs/building.md#with-a-gpu-optional)), the Gauss transforms run on the GPU, in single precision, at every level but the last. Measured 2026-12-23 on an RTX 2080 Ti with `OMP_NUM_THREADS=12`, single runs, all three modes in the same session:

| Method | 5,000 points: default / single precision / GPU | 20,000 points: default / single precision / GPU |
| --- | --- | --- |
| rigid | 0.29 / 0.13 / 0.29 s | 1.58 / 0.83 / **0.41 s** |
| tps_l2 | 3.1 / 2.1 / **1.0 s** | 32.2 / 19.5 / **8.4 s** |
| tps_kc | 2.9 / 1.7 / **1.7 s** | 31.3 / 16.9 / **7.4 s** |
| grbf_l2 | 7.6 / 5.6 / **4.6 s** | 57.3 / 42.1 / **30.1 s** |
| grbf_kc | 7.3 / 5.8 / **3.7 s** | 65.0 / 46.8 / **37.3 s** |

- **How:** each GPU thread sums one moving point's row over every fixed point, with the cutoff applied but no grid, so an evaluation costs about the same at every σ: 1.4 ms for 20,000 × 20,000 points, against 71 ms (double) and 33 ms (single precision) for the CPU hash grid at σ = 0.3. Each 256-point tile is summed in float and its subtotal added to a double total; rows are added on the host in index order, so results are deterministic. Errors against the double sums are about 1e-7 (cost) and up to 1e-6 (gradient) relative ([`bench_gauss_transform_cuda.cu`](../../bench/bench_gauss_transform_cuda.cu)).
- **What is left:** the last level, in double on the CPU's k-d tree, and the work outside the Gauss transforms. In the CPU profile at 20,000 points, the last level's k-d tree sums took 9% of TPS-KC's time and 21% of GRBF-KC's, and GRBF has more serial matrix work. Starting the GPU (about 0.2 s, once per process) is why rigid at 5,000 points gains nothing.
- **Accuracy:** off-surface RMS is unchanged (0.45–0.73%), and RMS to the true partners moves by up to 0.4 points. On the synthetic golden cases the GPU meets the single-precision thresholds except grbf_kc, whose face with a missing part (a failure on the CPU too) moves from 33% to 40% RMS (`SyntheticGpuTest`).
