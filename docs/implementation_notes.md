# gmmreg implementation: reproduction and improvements

*Last updated 2026-12-18.*

This document records what reproducing the paper's experiments with this repository showed, the bugs fixed along the way, performance work on the Gauss transform, and known open issues. The review of the paper itself is in [`paper_review.md`](paper_review.md), and its reception since 2011 in [`paper_reception.md`](paper_reception.md).

## Reproducing the dragon experiment

The repo's dragon pipeline (`expts/dragon/`) reproduces the paper's Table 2 closely, after fixing four bugs that the rotation-only metric partly hid.

| Pose difference | Paper (Table 2) | Repo, after #25 | Repo, after #26 |
| --- | --- | --- | --- |
| ±24° | 29/30 | 30/30 (mean error 2.11°) | 30/30 (1.82°) |
| ±48° | 20/30 | 22/30 (19.9°) | 24/30 (15.4°) |
| ±72° | 13/30 | 16/30 (47.5°) | 16/30 (40.3°) |
| ±96° | 2/30 | not run | 4/30 (125.3°; median 161.7°) |

Success = quaternion score above 0.99, as in the paper. Circular runs over the 15 downsampled Stanford dragon-stand scans with `dragon_stand.ini`. Mean rotation error in brackets. For comparison, the paper reports CPD at 26, 18, 14 and 3 of 30, and LM-ICP at 28, 19, 13 and 1 of 30, at ±24/48/72/96°.

At ±96° most pairs fail outright: the median error is 161.7°, so the optimizer usually converges to a nearly flipped pose rather than a slightly wrong one. The 4 successes beat the paper's 2, but this row is mostly a test of the starting pose, which a local method can't overcome.

**Bugs found and fixed**

1. **Ground-truth quaternion order (#25).** `dragonStandRight.conf` stores `tx ty tz qx qy qz qw`, scalar last; the preparation script read the scalar first.
2. **Ground-truth pose direction (#25).** The conf poses are the inverse of the scan-to-world poses `seq_rigid3d` expects. With only the order fixed, every 24° pair showed about 47° error.
3. **Wrong output translation (#26).** With normalization on, the saved rigid matrix kept the translation in normalized units with no centroid correction. Applying it could misalign scans badly (pair 5→6: median nearest-neighbor distance 0.011 → 0.25). The rotation was right, so the paper's rotation-only metric would not catch this. After the fix, the saved transforms bring the ±24° pairs from 0.0127 to 0.0022 on average.
4. **Rigid fit was a similarity (#26).** Model and scene were scaled by their own RMS radii, which differ by 3–5% on partial scans, so the fit implicitly rescaled the model. Rigid registration now uses one shared scale, which adds two successes at ±48°.

Stale prepared files masked bug 1 for a while: `prepare_data.py` skips existing files unless run with `--overwrite`.

## Implementation performance

At large σ the repo's default k-d-tree Gauss transform is slower than the exact sum; rigid registration now picks between them per σ level (#24), which made the full-resolution dragon pair 1.39× faster (79.7 s → 57.4 s) with the same result.

Time per cost-and-gradient evaluation, full-resolution dragon (41,841 × 34,836 points), 12 CPU cores, from `C++/bench_gauss_transform.cpp`:

| σ | Exact sum | k-d tree | Pairs inside cutoff |
| --- | --- | --- | --- |
| 0.5 | 2.33 s | 3.37 s | 66% |
| 0.2 | 2.20 s | 0.67 s | 13% |
| 0.1 | 2.51 s | 0.13 s | 2% |
| 0.05 | 2.96 s | 0.022 s | 0.3% |

- The crossover is near 45% of pairs inside the cutoff; the switch uses the exact sum above 40%, decided once per σ level so L-BFGS sees one smooth cost.
- End to end, L-BFGS needed 21 evaluations at σ = 0.5 and 12 at σ = 0.2; the saving at σ = 0.5 accounts for the whole speedup.
- On the downsampled clouds (about 1.5k points) each evaluation takes 5–8 ms, so speed is not an issue there.
- TPS/GRBF keep the k-d tree: switching moved their iteration-capped regression outputs without a speed gain on the small test sets.

## Deterministic Gauss transform sums

The TPS fish regression test (`TpsL2FishTest.OutputMatchesExpected`) failed occasionally in CI because the cost depended on the number of OpenMP threads.

- **Cause.** Both Gauss transform sums (exact and k-d tree) used an OpenMP `reduction`, which adds per-thread partial sums in arbitrary order. The cost then differed in its last bits from run to run, and L-BFGS, stopped at 51 evaluations, amplified that. On the fish TPS run, 12 threads gave 25 different values of the first parameter in 25 runs, spread over 0.012, the test's tolerance.
- **Fix.** Each row's sum goes to its own slot and the slots are added in index order. Results are now bit-identical for any thread count, and 1 to 12 threads give the same TPS output.
- **Test.** `GaussTransform.CostIndependentOfThreadCount` requires identical costs and gradients for 1, 2, 3 and 8 threads; it fails on the old code.
- The new TPS output is within 11% of the golden file's tolerances, so the golden file is unchanged.

## Open issues

- **The dragon pipeline scripts don't cover ±96°.** The ±96° result above came from running `seq_rigid3d` with steps 4 and 11 separately. `expts/dragon/run.sh` still runs steps 1, 2, 3, 12, 13 and 14 only, and `expts/dragon/summarize.py` has no ±96° group.
- **`final_rigid` stays in normalized units.** With normalization on, the raw rigid parameter vector is still written in normalized coordinates; only `final_rigid_matrix` (and `GetTransformMatrix()`) are converted to original coordinates. The header of `RigidRegistration` documents this.

## Sources

- Paper preprint: [`gmmreg_PAMI_preprint.pdf`](../gmmreg_PAMI_preprint.pdf), Table 2 and Section 6.1.2
- Pull requests in this repository: #24 (exact/k-d tree switch for rigid registration), #25 (dragon ground-truth poses), #26 (rigid normalization and output matrix)
- Benchmark: [`C++/bench_gauss_transform.cpp`](../C++/bench_gauss_transform.cpp)
- Dragon pipeline: [`expts/dragon/`](../expts/dragon/)
