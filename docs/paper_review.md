# Review of "Robust Point Set Registration Using Gaussian Mixture Models"

*Last updated 2026-12-18.*

This document reviews the TPAMI 2011 paper (preprint: [`gmmreg_PAMI_preprint.pdf`](../gmmreg_PAMI_preprint.pdf)): its theory, presentation and experiments. Related documents:

- [`paper_reception.md`](paper_reception.md): how the paper has been received since 2011.
- [`implementation_notes.md`](implementation_notes.md): this repository's implementation, the reproduction of the paper's experiments, and the fixes made along the way.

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
- **Rigid evaluation covers rotation only.** Translation is called insignificant for the dragon data, so translation errors in the method's output would go unnoticed. This happened in this repository's implementation; see [`implementation_notes.md`](implementation_notes.md).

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

## Sources

The review is based on the 14-page preprint in this repository.

- [`gmmreg_PAMI_preprint.pdf`](../gmmreg_PAMI_preprint.pdf)
- [IEEE DOI 10.1109/TPAMI.2010.223](https://doi.org/10.1109/tpami.2010.223) · [PubMed 21173443](https://pubmed.ncbi.nlm.nih.gov/21173443/?dopt=Abstract) · [ResearchGate](https://www.researchgate.net/publication/224207506_Robust_Point_Set_Registration_Using_Gaussian_Mixture_Models)
