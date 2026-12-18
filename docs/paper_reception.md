# Reception of "Robust Point Set Registration Using Gaussian Mixture Models"

*Last updated 2026-12-18.*

How the TPAMI 2011 paper (Bing Jian and Baba C. Vemuri, IEEE TPAMI 33(8):1633–1645) has been received over 15 years: how surveys and later work describe it, what built on it, the software that implements it, and common criticisms. The review of the paper itself is in [`paper_review.md`](paper_review.md).

The paper became a standard reference for registration based on probability distributions, usually cited with CPD (Myronenko & Song, TPAMI 2010): CPD for the likelihood approach, this paper for the L2 approach. Google Scholar lists 1,262 citations as of 2026-12-18; the [Scholar page](https://scholar.google.com/citations?view_op=view_citation&hl=en&user=awHqpKcAAAAJ&citation_for_view=awHqpKcAAAAJ:WF5omc3nYNoC) has the current count and per-year history, and the [list of citing papers](https://scholar.google.com/scholar?oi=bibs&hl=en&cites=9726255799141052989&as_sdt=5) shows who builds on it.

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

## Sources

Notes come from search results; follow-up work marked as background knowledge was not re-checked.

- [IEEE DOI 10.1109/TPAMI.2010.223](https://doi.org/10.1109/tpami.2010.223)
- [Google Scholar page for the paper](https://scholar.google.com/citations?view_op=view_citation&hl=en&user=awHqpKcAAAAJ&citation_for_view=awHqpKcAAAAJ:WF5omc3nYNoC)
- [Google Scholar: papers citing it](https://scholar.google.com/scholar?oi=bibs&hl=en&cites=9726255799141052989&as_sdt=5)
- [3D Registration in 30 Years: A Survey (arXiv 2412.13735)](https://arxiv.org/pdf/2412.13735)
- [Evaluation of Robust Point Set Registration Applied to Automotive Doppler Radar (arXiv 2204.09786)](https://arxiv.org/pdf/2204.09786)
- [An Adaptive Data Representation for Robust Point-Set Registration and Merging (arXiv 1511.04240)](https://arxiv.org/pdf/1511.04240)
- [Student's-t mixture non-rigid registration (Scientific Reports)](https://www.nature.com/articles/s41598-018-26288-6)
- [Inhomogeneous GMM non-rigid registration (The Visual Computer)](https://dl.acm.org/doi/10.1007/s00371-017-1444-z)
- [Dependent landmark drift (arXiv 1711.06588)](https://arxiv.org/pdf/1711.06588)
- [probreg l2dist_regs](https://probreg.readthedocs.io/en/latest/_modules/probreg/l2dist_regs.html) · [probreg on PyPI](https://pypi.org/project/probreg)
- [gmmreg-python](https://github.com/bing-jian/gmmreg-python)
- [OAR (ICLR 2025)](https://arxiv.org/html/2502.10704v1)
