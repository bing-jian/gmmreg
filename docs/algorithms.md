# How gmmreg registers point sets

Each point set becomes a Gaussian mixture, and a transformation moves the model's mixture until it overlaps the scene's as much as possible. This page illustrates the algorithms in the C++ code:

- the cost functions;
- the three transformation models;
- the coarse-to-fine schedule;
- the EM variants;
- the four ways the Gaussian sums are computed.

For the theory, see the [TPAMI 2011 paper](../gmmreg_PAMI_preprint.pdf).

![The fish model and scene point sets, the same points as overlapping Gaussian blurs, and the model after thin-plate spline L2 registration lying on the scene.](images/algo_fish.svg)

*This is the repo's fish test case (`C++/testdata/fish_full.ini`), drawn from its real data:*
- *Left: 98 model points (red) and 98 scene points (teal).*
- *Middle: each point drawn as a Gaussian of width σ, which is all the cost function sees.*
- *Right: the model after `tps_l2`, taken from the test's expected output. Its RMS error to the true positions is 0.003.*

## One entry point, two families of methods

`gmmreg_demo config.ini method` calls `gmmreg_api()`, and `RegistrationFactory` builds the method by name. Every method normalizes the points first and undoes it at the end. In between there are two families:
- The *direct* methods minimize a distance between two mixtures with L-BFGS.
- The *EM* methods alternate soft correspondences with a linear solve.

![Pipeline: config, load, normalize, then either the direct methods or the EM methods, then denormalize and write the outputs.](images/algo_pipeline.svg)

`RegistrationBase` handles normalization, I/O and timing, so methods differ only in how they move the model. Rigid normalizes both sets with one shared scale, so the rotation stays a rotation.

## The cost: how much two blurs overlap

The model points x<sub>i</sub>, moved by a transformation T, and the scene points y<sub>j</sub> become mixtures g<sub>m</sub> and g<sub>s</sub> with one shared width σ. Every term below is a *Gauss transform*, a double sum Σ<sub>i</sub>Σ<sub>j</sub> exp(−‖a<sub>i</sub> − b<sub>j</sub>‖² / σ²). So a cost and its gradient come from the same few sums.

![Two one-dimensional mixtures: badly aligned they overlap little; shifted toward each other they overlap more. The overlap is the cross term the cost rewards.](images/algo_overlap.svg)

| Cost | Methods | Formula |
| --- | --- | --- |
| L2 distance | `tps_l2`, `grbf_l2`, `rigid` | ∫(g<sub>m</sub> − g<sub>s</sub>)² = ∫g<sub>m</sub>² − 2∫g<sub>m</sub>g<sub>s</sub> + const |
| Kernel correlation | `tps_kc`, `grbf_kc` | −(∫g<sub>m</sub>g<sub>s</sub>)² / ∫g<sub>m</sub>² |

- **The self term ∫g<sub>m</sub>²** keeps the model from collapsing onto dense parts of the scene. Under a rigid motion it's constant, so `rigid` just maximizes the overlap.
- **L2 is robust to outliers:** a stray point adds only a bounded amount.
- **Kernel correlation** uses the same two sums, combined as a ratio, after Tsin and Kanade (ECCV 2004).
- **Smoothness penalty:** non-rigid costs add λ times the warp's bending energy: tr(W<sup>T</sup>KW) for TPS and tr(W<sup>T</sup>GW) for GRBF. λ is set per level (`lambda = .1 .02 .01 .02`).

## Three ways the model may move

The transformation decides what the optimizer searches over. Rigid has a handful of parameters. TPS and GRBF put weights on control points (`ctrl_pts`) and interpolate a smooth warp between them.

![A grid under the three transformations: rigid rotates and shifts it, thin-plate spline bends it globally, Gaussian RBF bends it locally around control points.](images/algo_transforms.svg)

- **Rigid:**
  - 2-D: [t<sub>x</sub>, t<sub>y</sub>, θ]. 3-D: a quaternion plus a translation, 7 numbers.
  - Optimized with bounded L-BFGS-B. `final_rigid` holds the result as a homogeneous matrix.
- **Thin-plate spline:**
  - An affine part, (d+1)×d, plus a non-linear part on the control points, (n−d−1)×d.
  - The affine part costs nothing to bend and can be frozen per level (`fix_affine`).
  - The non-linear part pays λ·tr(W<sup>T</sup>KW) with the TPS kernel U(r).
- **Gaussian RBF:**
  - Displacement = Σ<sub>k</sub> w<sub>k</sub> exp(−‖x − c<sub>k</sub>‖² / β²), giving n×d weights.
  - Each control point moves only what lies within about β of it (dashed circles in the figure). A small β allows local deformation, and a large one is nearly rigid.
  - There is no separate affine part.

## Coarse to fine: start blurry, sharpen

A wide σ makes the cost smooth with a single basin. A narrow σ is precise but full of local minima. So the direct methods run L-BFGS once per level (`level = 4`, `sigma = .3 .2 .1 .05`), and each level starts where the previous one stopped.

![The cost of shifting a 1-D model over a scene at four widths: wide is a single smooth basin, narrow has several minima; each level starts from the previous level's minimum.](images/algo_multiscale.svg)

This is a real calculation: the L2 cost of sliding a 1-D model over a 1-D scene.
- From the hollow dot, the widest σ already finds the right basin, and each narrower level only sharpens it (filled dots).
- The finest σ alone, from the same start, stops in the nearest dip (×).
- Each level also has its own evaluation budget (`max_function_evals = 100 200 300 400`) and its own λ.

## EM methods: soft matches, then a linear solve

`em_tps` (after Chui and Rangarajan, 2003) and `em_grbf` (after Coherent Point Drift, Myronenko et al., 2006) use no gradient-based optimizer. Each pass works in two steps:
- **E-step:** estimate how likely each model point is to be each scene point's partner.
- **M-step:** solve for the warp that best fits those estimates.

σ shrinks a little after every pass.

![EM loop: E-step computes match probabilities with an outlier term, M-step solves a linear system for the warp, repeated at one sigma, then sigma is annealed; the run stops when the model stops moving, after max_iter, or when the E-step has no answer.](images/algo_em.svg)

The last stop condition comes from PR #61:
- **The old problem:** with partial data, annealing drove σ down until the scene's unmatched tail had no partner within reach. P then came back as zeros, and the GRBF solve reset W to 0, throwing away the deformation.
- **The fix:** the run now stops at the last good warp.
- **The effect:** on the partial fish, `em_grbf`'s error dropped from 0.143 to 0.037.

## Four engines for the same double sum

Every cost evaluation needs Σ<sub>i</sub>Σ<sub>j</sub> exp(−‖a<sub>i</sub> − b<sub>j</sub>‖² / σ²), which is m×n terms when computed exactly. Most terms are negligible, though: beyond r = 3.03σ each one is below 10<sup>−4</sup>, and the cutoff engines skip them.

![Four ways to sum Gaussians for one query point: exact visits every scene point, the k-d tree visits only points within radius r, the hash grid scans the 3 by 3 cells around the query, and the GPU gives each row its own thread.](images/algo_gauss_transforms.svg)

All four views show the sum for one query point (red), and a line is a term that gets computed. The k-d tree and the hash grid compute the same terms in a different order. Both add each row's terms in index order, so results don't depend on the number of OpenMP threads.

![Which engine runs: the GPU when gpu is on and this is not the last level; otherwise the hash grid when the data are 2-D or 3-D and more than 1 percent of pairs fall within the cutoff; otherwise the k-d tree.](images/algo_engine_choice.svg)

- **When the choice is made:** once per σ level, from a sampled estimate of the pair fraction (`UseHashGrid`).
- **The last level** always runs on the CPU in double precision.
- **`single_precision`** similarly lets the hash grid sum in float on the earlier levels.

## Editing the diagrams

[`diagrams/algorithms.html`](diagrams/algorithms.html) is the source: one self-contained page that draws every figure. The fish data in it comes from `C++/testdata`, and the 1-D curves are computed when the page loads.

To regenerate the SVGs after editing it, run this (it needs Chrome or Chromium):

```bash
python3 docs/diagrams/export_svgs.py
```

The script renders the page headless and writes each diagram to `docs/images/algo_*.svg`. Each file gets its own background, so it reads the same in light and dark themes.
