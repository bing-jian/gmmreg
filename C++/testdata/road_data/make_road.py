#!/usr/bin/env python3
"""Make rigid 2D test cases with ground truth from the CMU road points.

Each case rotates the road (../cmu_road_data.txt, 277 points) about its
centroid by a fixed angle, shifts it, and degrades the result to make the
scene; the model is the unmodified road. Degradations:

  clean     the moved points only
  noise     plus Gaussian jitter on every point
  outliers  plus 50% extra points scattered uniformly around the shape
  missing   with the quarter of the points nearest one random point removed

Scene rows are shuffled. For case road_<angle>_<degradation> this writes,
into this folder:

  <name>_scene.txt  the scene points
  <name>_truth.txt  for each model point, its row in the scene, or -1 if it
                    was removed

Sizes are relative to the road's scale s, the RMS distance of its points
from their centroid (13.4), and match ../synthetic_data/make_synthetic.py.

Usage: python3 make_road.py   (needs numpy; the output is committed)
"""
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROAD = os.path.join(HERE, "..", "cmu_road_data.txt")
ANGLES = [30, 60, 90]     # degrees, counter-clockwise
DEGRADATIONS = ["clean", "noise", "outliers", "missing"]
SEED = 20261221

SHIFT = 0.25              # x s, in a random direction
NOISE = 0.03              # x s (standard deviation per coordinate)
OUTLIER_FRACTION = 0.5    # extra points, as a fraction of the road's points
MISSING_FRACTION = 0.25   # points removed


def move(x, degrees, rng):
    """Rotates x about its centroid and shifts it by SHIFT * s."""
    centre = x.mean(0)
    c = x - centre
    s = np.sqrt((c ** 2).sum(1).mean())
    t = np.radians(degrees)
    R = np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]])
    phi = rng.uniform(0, 2 * np.pi)
    return c @ R.T + centre + SHIFT * s * np.array([np.cos(phi), np.sin(phi)]), s


def degrade(y, kind, s, rng):
    """Returns (scene points, source row of each scene point or -1 for an outlier)."""
    n, d = y.shape
    source = np.arange(n)
    if kind == "noise":
        y = y + rng.normal(0, NOISE * s, y.shape)
    elif kind == "outliers":
        lo, hi = y.min(0), y.max(0)
        pad = 0.1 * (hi - lo)
        extra = rng.uniform(lo - pad, hi + pad, (int(OUTLIER_FRACTION * n), d))
        y = np.vstack([y, extra])
        source = np.r_[source, -np.ones(len(extra), int)]
    elif kind == "missing":
        centre = y[rng.integers(n)]
        keep = np.argsort(((y - centre) ** 2).sum(1))[int(MISSING_FRACTION * n):]
        keep.sort()
        y, source = y[keep], source[keep]
    return y, source


def make_case(x, degrees, kind, rng):
    """Returns (scene, truth) for one case."""
    y, s = move(x, degrees, rng)
    scene, source = degrade(y, kind, s, rng)
    order = rng.permutation(len(scene))
    scene, source = scene[order], source[order]
    truth = -np.ones(len(x), int)
    truth[source[source >= 0]] = np.flatnonzero(source >= 0)
    return scene, truth


def main():
    rng = np.random.default_rng(SEED)
    x = np.loadtxt(ROAD)
    for degrees in ANGLES:
        for kind in DEGRADATIONS:
            scene, truth = make_case(x, degrees, kind, rng)
            name = f"road_{degrees}_{kind}"
            np.savetxt(os.path.join(HERE, f"{name}_scene.txt"), scene, fmt="%.6f")
            np.savetxt(os.path.join(HERE, f"{name}_truth.txt"), truth, fmt="%d")
            print(f"{name}: {len(scene)} scene points, "
                  f"{np.sum(truth >= 0)}/{len(x)} model points have a partner")


if __name__ == "__main__":
    main()
