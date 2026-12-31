# gmmreg implementation: reproduction and improvements

*Last updated 2026-12-30.*

This document records what reproducing the paper's experiments with this repository showed, the bugs fixed along the way, performance work on the Gauss transform, and known open issues. The review of the paper itself is in [`paper_review.md`](paper_review.md), and its reception since 2011 in [`paper_reception.md`](paper_reception.md).

## Reproducing the dragon experiment

The repo's dragon pipeline (`expts/dragon/`) reproduces the paper's Table 2 closely, after fixing four bugs that the rotation-only metric partly hid.

| Pose difference | Paper (Table 2) | Repo, after #25 | Repo, after #26 |
| --- | --- | --- | --- |
| ±24° | 29/30 | 30/30 (mean error 2.11°) | 30/30 (1.82°) |
| ±48° | 20/30 | 22/30 (19.9°) | 24/30 (15.4°) |
| ±72° | 13/30 | 16/30 (47.5°) | 16/30 (40.3°) |
| ±96° | 2/30 | not run | 4/30 (125.3°; median 161.7°) |

Success = quaternion score above 0.99, as in the paper. Circular runs over the 15 downsampled Stanford dragon-stand scans with `dragon_stand.ini`; `expts/dragon/run.sh` produces all four rows. Mean rotation error in brackets. For comparison, the paper reports CPD at 26, 18, 14 and 3 of 30, and LM-ICP at 28, 19, 13 and 1 of 30, at ±24/48/72/96°.

At ±96° most pairs fail outright: the median error is 161.7°, so the optimizer usually converges to a nearly flipped pose rather than a slightly wrong one. The 4 successes beat the paper's 2, but this row is mostly a test of the starting pose, which a local method can't overcome.

**Bugs found and fixed**

1. **Ground-truth quaternion order (#25).** `dragonStandRight.conf` stores `tx ty tz qx qy qz qw`, scalar last; the preparation script read the scalar first.
2. **Ground-truth pose direction (#25).** The conf poses are the inverse of the scan-to-world poses `seq_rigid3d` expects. With only the order fixed, every 24° pair showed about 47° error.
3. **Wrong output translation (#26).** With normalization on, the saved rigid matrix kept the translation in normalized units with no centroid correction. Applying it could misalign scans badly (pair 5→6: median nearest-neighbor distance 0.011 → 0.25). The rotation was right, so the paper's rotation-only metric would not catch this. After the fix, the saved transforms bring the ±24° pairs from 0.0127 to 0.0022 on average.
4. **Rigid fit was a similarity (#26).** Model and scene were scaled by their own RMS radii, which differ by 3–5% on partial scans, so the fit implicitly rescaled the model. Rigid registration now uses one shared scale, which adds two successes at ±48°.

Stale prepared files masked bug 1 for a while: `prepare_data.py` skips existing files unless run with `--overwrite`.

## Implementation performance

The L2 cost and its gradient are Gauss transforms: Gaussian sums over all model–scene pairs. The repo computes them three ways: the exact O(mn) sum, a k-d tree (nanoflann) that keeps pairs within the 3.03σ cutoff, and a uniform hash grid that keeps the same pairs. Rigid registration picks the hash grid or the k-d tree per σ level (#33). Before that it picked the exact sum or the k-d tree (#24).

Time per cost-and-gradient evaluation, full-resolution dragon (41,841 × 34,836 points), 12 CPU cores, from `C++/bench/bench_gauss_transform.cpp`:

| σ | Exact sum | k-d tree | Hash grid | Pairs inside cutoff |
| --- | --- | --- | --- | --- |
| 0.5 | 2.1 s | 3.05 s | 1.05 s | 66% |
| 0.2 | 2.1 s | 0.65 s | 0.45 s | 13% |
| 0.1 | 2.1 s | 115 ms | 118 ms | 2% |
| 0.05 | 2.3 s | 24 ms | 22 ms | 0.3% |
| 0.02 | 2.3 s | 3 ms | 2–8 ms | 0.02% |

- **Why the grid wins at large σ.** Its cells are at least as wide as the cutoff and points are sorted by cell, so a query scans a few contiguous runs of memory with no tree traversal. When most candidates are inside the cutoff, that beats both the k-d tree's traversal and the exact sum's evaluation of every pair. At small σ the k-d tree prunes better.
- **The switch.** `UseHashGrid` picks the grid above 1% of pairs inside the cutoff, decided once per σ level so L-BFGS sees one smooth cost. The grid and the k-d tree compute the same sum, up to summation order.
- **End to end** (full-resolution dragon, 0° vs 24°): 79.7 s with the k-d tree alone; 57.4 s with the exact/k-d switch (#24), measured before #26 changed the evaluation counts; 59–65 s on master before #33, and 30–31 s with the hash grid. The rotation error (0.40°) and evaluation counts (24 at σ = 0.5, 11 at σ = 0.2) are the same with and without the grid.
- **Accuracy.** In the dragon experiment the grid gives the same success counts as the exact/k-d switch in every row.
- **Small clouds.** On the downsampled clouds (about 1.5k points) each evaluation takes a few milliseconds, so speed is not an issue there.
- **TPS/GRBF** keep the k-d tree: switching them moved their iteration-capped regression outputs without a speed gain on the small test sets.
- **nanoflann** was upgraded from 1.3.0 to 1.14.0 (#32), with identical results and no measurable speed change.

## Deterministic Gauss transform sums

The TPS fish regression test (`TpsL2FishTest.OutputMatchesExpected`) failed occasionally in CI because the cost depended on the number of OpenMP threads.

- **Cause.** Both Gauss transform sums (exact and k-d tree) used an OpenMP `reduction`, which adds per-thread partial sums in arbitrary order. The cost then differed in its last bits from run to run, and L-BFGS, stopped at 51 evaluations, amplified that. On the fish TPS run, 12 threads gave 25 different values of the first parameter in 25 runs, spread over 0.012, the test's tolerance.
- **Fix.** Each row's sum goes to its own slot and the slots are added in index order. Results are now bit-identical for any thread count, and 1 to 12 threads give the same TPS output.
- **Test.** `GaussTransform.CostIndependentOfThreadCount` requires identical costs and gradients for 1, 2, 3 and 8 threads; it fails on the old code.
- The new TPS output is within 11% of the golden file's tolerances, so the golden file is unchanged.

## From vnl to Eigen

Up to v1.3-vnl, the C++ code used VXL's vnl for matrices, file reading and optimization. VXL has to be built from source, which is why the code only built in the Docker image. It now uses the header-only [Eigen](https://eigen.tuxfamily.org/) instead, and VXL is not needed. CMake uses an installed Eigen 3.4 or newer if it finds one and otherwise downloads Eigen 5.0.1, checked against its SHA-256. What the change kept and what it changed:

- **Same basis.** `final_tps` holds coordinates in the null space basis, which `gmmreg_transform` rebuilds. It used `vnl_qr` before; Eigen's Householder QR gives the same basis, signs included (`TpsNullSpace.KeepsTheBasisOfSavedFiles`).
- **Single-threaded Eigen.** Eigen's OpenMP matrix product blocks its work differently with one thread than with several, so its results change in the last bits with `OMP_NUM_THREADS` (checked: identical hashes for 2 to 12 threads, different for 1). The build defines `EIGEN_DONT_PARALLELIZE` to keep results independent of the thread count, as in [the section on deterministic sums](#deterministic-gauss-transform-sums); gmmreg parallelizes its own loops instead.
- **Speed.** On the golden cases (synthetic and NeuroPAL, 16 per method, Ryzen 5 5600X), TPS takes about 40% less time than with vnl at 1 and at 6 threads, and GRBF 35% less at 1 thread and 47% less at 6. For TPS the gain is about 30% on the 1,000-point scaling case and under 10% at 5,000 and 20,000 points.
- **Accuracy.** The first 20 evaluations per level give the same output as vnl to the printed digits on the fish and face examples. After that, rounding differences grow, because the order of the sums changed. TPS results are that sensitive with vnl too: with inputs changed by about 1 part in 10¹² (10 draws), the RMS error of `tps_l2` on the synthetic fish with a missing part ranges over 3.8–7.2 with vnl and 3.8–7.3 with Eigen, and the mean over the 16 cases is 3.06 ± 0.09 and 3.01 ± 0.11. GRBF behaves the same way: 6.76 ± 0.12 and 6.84 ± 0.16 for `grbf_l2`, 6.51 ± 0.34 and 6.45 ± 0.32 for `grbf_kc`. So compare builds over several such draws, not on one run.
- **The EM systems.** The matrix `em_grbf` solves with at every step is symmetric, so it now uses LDLT instead of QR. On the same 16 cases at 1 thread it takes 6.9 s, against 35.4 s with vnl and 9.6 s with Eigen's QR; `em_tps` takes 2.8 s against 4.0 s. The RMS errors agree with vnl's to three decimals on every case. With wide kernels the system is close to singular, so the `em_grbf` weights (`final_params`) are not well determined: changing the inputs by 1 part in 10¹² changes them completely with vnl as well, while the registered points stay the same.
- **Same optimizers, without VXL.** `vnl_lbfgs` and `vnl_lbfgsb` wrap the netlib L-BFGS and L-BFGS-B codes. Those C files are now copied unmodified into `third_party/lbfgs` and wrapped by `gmmreg/optimizer.h`, instead of switching to another implementation, so results do not change: test runs evaluated the same points as vnl to the last bit, and all 201 golden runs gave the same errors as before. `optimizer_test` compares with values recorded from vnl.
- **Normalization keeps vnl's order of sums.** Every registration starts by normalizing its inputs, so a different last bit there is enough to change TPS and GRBF results. `normalization_utils.cc` adds in index order, like vnl, and is compiled without `-ffast-math`. On 201 golden runs the output is the same as before the change, except in one NeuroPAL case for the four L2 and KC methods, and in one failing dragon pair for `rigid` (rounding). In the NeuroPAL case, whose point set has an odd number of coordinates, the earlier build divided the last coordinate by the scale and multiplied the others by its reciprocal, an accident of how the compiler vectorized the loop.
- **Files.** `gmmreg/utils/io_utils.h` writes the same text as vnl. It reads the same numbers, but reports an error where vnl silently stopped reading: at something that is not a number (a comma, a word after the last row). It also keeps the last value of a one-column file without a newline at the end, which vnl dropped.
- **Eigen versions.** The numbers in this section were measured with Eigen 3.4.1. Between 3.4.1 and 5.0.1, only the TPS results change, by rounding: over 10 draws of inputs changed by about 1 part in 10¹², the mean RMS error on the 16 cases is 3.01 ± 0.10 and 3.05 ± 0.08 for `tps_l2`, and 3.07 ± 0.11 and 3.07 ± 0.10 for `tps_kc`. The other methods give the same errors on the golden cases.
- **Eigen 3.4.0's 4×4 inverse.** With `-ffast-math`, `Matrix4d::inverse()` gives wrong results in Eigen 3.4.0, the version in Ubuntu 24.04; 3.4.1 is fine. Only the golden cases invert 4×4 matrices, and they use `golden::InversePose` instead.

## Open issues

- **`final_rigid` stays in normalized units.** With normalization on, the raw rigid parameter vector is still written in normalized coordinates; only `final_rigid_matrix` (and `GetTransformMatrix()`) are converted to original coordinates. The header of `RigidRegistration` documents this.

## Sources

- Paper preprint: [`gmmreg_PAMI_preprint.pdf`](../gmmreg_PAMI_preprint.pdf), Table 2 and Section 6.1.2
- Pull requests in this repository: #24 (exact/k-d tree switch for rigid registration), #25 (dragon ground-truth poses), #26 (rigid normalization and output matrix), #32 (nanoflann 1.14.0 and the hash grid benchmark), #33 (hash grid for rigid registration)
- Benchmark: [`C++/bench/bench_gauss_transform.cpp`](../C++/bench/bench_gauss_transform.cpp)
- Dragon pipeline: [`expts/dragon/`](../expts/dragon/)
