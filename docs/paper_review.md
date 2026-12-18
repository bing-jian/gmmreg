# Review of "Robust Point Set Registration Using Gaussian Mixture Models"

*Last updated 2026-12-18.*

This document reviews the TPAMI 2011 paper (preprint: [`gmmreg_PAMI_preprint.pdf`](../gmmreg_PAMI_preprint.pdf)), summarizes how it has been received, and records what reproducing its experiments with this repository showed.

## Summary and overall assessment

The paper's argument holds up and the derivations checked are correct, apart from one missing constant and some notation slips. The main weaknesses are missing experimental details, a few numbers that disagree between text and figures, and typos.

**The paper.** Bing Jian and Baba C. Vemuri, "Robust Point Set Registration Using Gaussian Mixture Models", IEEE TPAMI 33(8):1633–1645, 2011. It:

- represents each point set as a Gaussian mixture and registers them by minimizing the L2 distance between the mixtures, which has a closed form and behaves like the robust L2E estimator;
- places ICP, EM methods (TPS-RPM, CPD) and kernel correlation in one family of divergences (Fig. 3);
- tests rigid and non-rigid registration on 2D shapes, range scans, images and motion capture.

**What works well**

- Fig. 3 ties the methods together clearly, and the derivations agree: Eq. 12 reduces to Eq. 3 with φ = 1, γ = α, and Eq. 11 with β = 1 gives Eq. 10.
- The 1D examples (Figs. 1–2) show why L2 is more robust than log-likelihood and how the scale shapes the cost surface.
- The rigid-motion gradient (Eq. 13) is correct: ∂F/∂R = GᵀM₀ when M = M₀Rᵀ + t.

## Technical issues

Six technical issues; none changes the paper's conclusions, but the first two are errors in printed formulas.

1. **Eq. 6 (KL between two Gaussians) is missing the −d term.** The correct form is

   ```
   KL = ½ ( log(|Σ₂|/|Σ₁|) + tr(Σ₂⁻¹Σ₁) + (μ₁−μ₂)ᵀ Σ₂⁻¹ (μ₁−μ₂) − d )
   ```

   The term is constant, so the argument is unaffected, but the formula as printed is wrong.
2. **Page 5: minⱼ KL(fᵢ‖gⱼ) "corresponds to the minimum Euclidean distance".** With equal spherical covariances it is the squared distance divided by 2σ². The ICP analogy holds; the wording should say squared.
3. **Page 4: Eq. 3 has no closed form "for 0 < α < 2 except α = 1".** The family is normally used with α in (0, 1], and any integer α (including 2) has a closed form for Gaussian mixtures. The point is that α = 1 is the only integer in (0, 1].
4. **A / Aᵀ mismatch in the TPS section.** The model is written M − M₀ = [1|M₀]Aᵀ + UNv, but Eq. 14 gives ∂F/∂A = [1|M₀]ᵀG, which has the shape of Aᵀ. Writing M − M₀ is also unusual if A is the full affine part. The convention should be stated.
5. **Algorithm 1, line 7** should read θ ← argmin_θ f, not argmin_T.
6. **The rigid success threshold is loose.** A quaternion dot product above 0.99 equals cos(θ/2) > 0.99, which allows up to about 16° of rotation error. Table 2's initial-alignment scores are cos(12°), cos(24°) and so on, so the reader can check this. Stating the threshold in degrees and adding median rotation error would help.

## Experimental and reproducibility gaps

The experiments support the claims qualitatively, but the paper omits the settings needed to reproduce them and never tests its own general framework.

- **No experiment uses the divergence family.** Only α = 1 (L2), kernel correlation and EM are tested. A small sweep of α on the fish occlusion experiment would back up the robustness–efficiency trade-off claimed in Fig. 3.
- **Parameter settings are not reported:** the starting σ, how σ is reduced, λ, control-point placement, and the correspondence threshold for Algorithm 1's restarts.
- **The EM baselines are the authors' reimplementations.** Section 6.2 and Fig. 10 label them as the Chui–Rangarajan and Myronenko methods. The paper should say whether they include the outlier component and annealing, since Section 4 credits those for the originals' robustness.
- **Several results are only described in words.** The bunny outlier test ("quite accurately even at 50%") and "less than 80 seconds" for all three methods have no per-method numbers.
- **Table 1 never defines a successful 2D alignment.**
- **Rigid evaluation covers rotation only.** Translation is called insignificant for the dragon data, so translation errors in the method's output would go unnoticed (see [Reproducing the dragon experiment](#reproducing-the-dragon-experiment)).

## Inconsistencies, typos and dead links

Four mismatches between text and figures, about a dozen typos, and links that have mostly died since 2011.

**Text and figures disagree**

| Where | Text says | Figure or data shows |
| --- | --- | --- |
| CMU house, Section 6.2.2 | Accuracy thresholds from 0 to 10 pixels | Fig. 12 x-axis runs 0 to 4.0 pixels |
| Fig. 13 caption | Axis unit is cm | Recall plots are labelled mm |
| Fig. 9 | — | Accuracy threshold (0–0.02) has no unit; probably normalized coordinates |
| Dragon stand, p. 9 | "In-plane rotations" | The turntable rotates about the vertical axis, out of the image plane |

**Typos**

- "the the": abstract ("based on the the L2"), p. 4 ("the the following formula"), conclusion.
- "an joint optimization" (p. 2); "as shown in Fig In this scenario" (p. 4, figure number missing); "essentially same" (p. 6); "can be adapted" for "adopted" (p. 7); "With same amount" and "did same experiments" (pp. 8–9); "in the form of the a divergence family" and "should be worthy for" (p. 13).
- References: [26] "Jone Wiley", [45] "comarison", [56] "Vomputer Vision".

**Dead links**

- gmmreg.googlecode.com (p. 2) has been dead since Google Code shut down in 2016; the code now lives in this repository.
- Dataset links (ufl.edu/~anand, ogi.edu/~myron, vasc.ri.cmu.edu, accad.osu.edu) are probably dead too; not checked.

## Reception over 15 years

The paper became a standard reference for registration based on probability distributions, usually cited with CPD (Myronenko & Song, TPAMI 2010): CPD for the likelihood approach, this paper for the L2 approach. No reliable citation count was found; Google Scholar or Semantic Scholar has the current figure for DOI 10.1109/TPAMI.2010.223.

**How the community describes it**

- The 2024 survey [3D Registration in 30 Years](https://arxiv.org/pdf/2412.13735) credits it with introducing registration by minimizing the L2 distance between two mixtures, robust to noise and outliers.
- A 2022 [radar registration evaluation](https://arxiv.org/pdf/2204.09786) notes that most recent work uses Jian's closed-form L2 between mixtures to compare distributions.
- Later papers repeat its argument that L2E is robust while maximum likelihood (KL) is not, e.g. the 2015 [adaptive data representation](https://arxiv.org/pdf/1511.04240) paper.

**Work that built on it** (from search results and background knowledge; how each cites the paper was not checked)

- **Better optimization:** global branch-and-bound on the same cost (GOGMA, CVPR 2016); a support-vector representation (SVR, ICCV 2015).
- **Other divergences and groupwise registration:** Cauchy–Schwarz (Hasanbelliu et al., TPAMI 2014); Jensen–Rényi and related divergences for many shapes at once (refs [58–60]).
- **Robust non-rigid variants:** robust L2E estimation of the transformation (Ma et al., IEEE TSP 2015); [Student's-t](https://www.nature.com/articles/s41598-018-26288-6) and [inhomogeneous Gaussian](https://dl.acm.org/doi/10.1007/s00371-017-1444-z) mixtures, which use it as a baseline.
- **Standard baseline** in later mixture-based papers: GMMTree and hierarchical mixtures (Eckart et al.), DeepGMR, FilterReg.
- **2025:** [OAR](https://arxiv.org/html/2502.10704v1) (ICLR 2025) cites it in related work; its correntropy loss is a close relative of the L2 cost.

**Software.** This repository and [gmmreg-python](https://github.com/bing-jian/gmmreg-python) are the reference implementations. The widely used [probreg](https://probreg.readthedocs.io/en/latest/_modules/probreg/l2dist_regs.html) library includes "GMMReg (2011)" with rigid and TPS modes and Open3D support, likely how most people use it today.

**Common criticisms**

- **Speed and scale:** the 2024 survey groups it with mixture methods as much slower than ICP and hard to scale, since every point is a component and the pairwise sum costs O(mn).
- **Sensitivity to the starting pose,** like any local method (Table 2's ±96° row).
- **Overshadowed by CPD in practice:** CPD had an easy MATLAB release and an explicit outlier component, so it became the common default; GMMReg is more often a comparison than the method chosen.

Its practical impact peaked around 2011–2018, before learned registration took over rigid 3D scans; its central idea, Gaussian-kernel costs, is still active.

## Reproducing the dragon experiment

The repo's dragon pipeline (`expts/dragon/`) reproduces the paper's Table 2 closely, after fixing four bugs that the rotation-only metric partly hid.

| Pose difference | Paper (Table 2) | Repo, after #25 | Repo, after #26 |
| --- | --- | --- | --- |
| ±24° | 29/30 | 30/30 (mean error 2.11°) | 30/30 (1.82°) |
| ±48° | 20/30 | 22/30 (19.9°) | 24/30 (15.4°) |
| ±72° | 13/30 | 16/30 (47.5°) | 16/30 (40.3°) |

Success = quaternion score above 0.99, as in the paper. Circular runs over the 15 downsampled Stanford dragon-stand scans with `dragon_stand.ini`. The ±96° row is not run yet: `run.sh` skips steps 4 and 11.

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

## Sources

The technical review is based on the 14-page preprint in this repository. Reception notes come from search results; follow-up work marked as background knowledge was not re-checked.

- [IEEE DOI 10.1109/TPAMI.2010.223](https://doi.org/10.1109/tpami.2010.223) · [PubMed 21173443](https://pubmed.ncbi.nlm.nih.gov/21173443/?dopt=Abstract) · [ResearchGate](https://www.researchgate.net/publication/224207506_Robust_Point_Set_Registration_Using_Gaussian_Mixture_Models)
- [3D Registration in 30 Years: A Survey (arXiv 2412.13735)](https://arxiv.org/pdf/2412.13735)
- [Evaluation of Robust Point Set Registration Applied to Automotive Doppler Radar (arXiv 2204.09786)](https://arxiv.org/pdf/2204.09786)
- [An Adaptive Data Representation for Robust Point-Set Registration and Merging (arXiv 1511.04240)](https://arxiv.org/pdf/1511.04240)
- [Student's-t mixture non-rigid registration (Scientific Reports)](https://www.nature.com/articles/s41598-018-26288-6)
- [Inhomogeneous GMM non-rigid registration (The Visual Computer)](https://dl.acm.org/doi/10.1007/s00371-017-1444-z)
- [Dependent landmark drift (arXiv 1711.06588)](https://arxiv.org/pdf/1711.06588)
- [probreg l2dist_regs](https://probreg.readthedocs.io/en/latest/_modules/probreg/l2dist_regs.html) · [probreg on PyPI](https://pypi.org/project/probreg)
- [gmmreg-python](https://github.com/bing-jian/gmmreg-python)
- [OAR (ICLR 2025)](https://arxiv.org/html/2502.10704v1)
- Pull requests #24 (exact/k-d tree switch), #25 (dragon ground truth), #26 (rigid normalization) in this repository
