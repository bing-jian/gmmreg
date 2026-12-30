#!/usr/bin/env python3
"""Make synthetic non-rigid test cases with ground truth from the fish and face.

Each case takes a shape (the model), applies a known random smooth warp, and
degrades the result to make the scene:

  clean     the warped points only
  noise     plus Gaussian jitter on every point
  outliers  plus 50% extra points scattered uniformly around the shape
  missing   with the quarter of the points nearest one random point removed

Scene rows are shuffled. For case <name> this writes, into this folder:

  <name>_scene.txt  the scene points
  <name>_truth.txt  for each model point, its row in the scene, or -1 if it
                    was removed

The model is the unmodified shape: ../fish_data/fish_X.txt (2D, 98 points)
or ../face_data/face_X.txt (3D, 392 points).

Every size is relative to the shape's scale s, the RMS distance of its points
from their centroid, so the same settings suit both shapes.

Usage: python3 make_synthetic.py   (needs numpy; the output is committed)
"""
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SHAPES = {
    "fish": os.path.join(HERE, "..", "fish_data", "fish_X.txt"),
    "face": os.path.join(HERE, "..", "face_data", "face_X.txt"),
}
DEGRADATIONS = ["clean", "noise", "outliers", "missing"]
SEED = 20261220

MAX_ROTATION_DEG = 20     # about a random axis (3D) or the plane (2D)
SCALE_RANGE = (0.9, 1.1)  # per axis
SHEAR = 0.1               # off-diagonal terms, uniform in [-SHEAR, SHEAR]
BUMPS = 4                 # Gaussian bumps in the smooth displacement
BUMP_WIDTH = 0.5          # x s (standard deviation)
BUMP_AMPLITUDE = 0.15     # x s (standard deviation per axis)
NOISE = 0.03              # x s (standard deviation per coordinate)
OUTLIER_FRACTION = 0.5    # extra points, as a fraction of the shape's points
MISSING_FRACTION = 0.25   # points removed


def rotation(rng, d):
    angle = np.radians(rng.uniform(-MAX_ROTATION_DEG, MAX_ROTATION_DEG))
    if d == 2:
        c, s = np.cos(angle), np.sin(angle)
        return np.array([[c, -s], [s, c]])
    axis = rng.normal(size=3)
    axis /= np.linalg.norm(axis)
    K = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    return np.eye(3) + np.sin(angle) * K + (1 - np.cos(angle)) * K @ K   # Rodrigues


def warp(x, rng):
    """A random affine map near a rotation, plus a smooth displacement."""
    n, d = x.shape
    centre = x.mean(0)
    c = x - centre
    s = np.sqrt((c ** 2).sum(1).mean())
    A = rotation(rng, d) @ (np.diag(rng.uniform(*SCALE_RANGE, d))
                            + rng.uniform(-SHEAR, SHEAR, (d, d)) * (1 - np.eye(d)))
    y = c @ A.T
    for p, a in zip(c[rng.choice(n, BUMPS, replace=False)],
                    rng.normal(0, BUMP_AMPLITUDE * s, (BUMPS, d))):
        y += np.exp(-((c - p) ** 2).sum(1) / (2 * (BUMP_WIDTH * s) ** 2))[:, None] * a
    return y + centre, s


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


def main():
    rng = np.random.default_rng(SEED)
    for shape, path in SHAPES.items():
        x = np.loadtxt(path)
        for kind in DEGRADATIONS:
            y, s = warp(x, rng)
            scene, source = degrade(y, kind, s, rng)
            order = rng.permutation(len(scene))
            scene, source = scene[order], source[order]
            truth = -np.ones(len(x), int)
            truth[source[source >= 0]] = np.flatnonzero(source >= 0)
            name = f"{shape}_{kind}"
            np.savetxt(os.path.join(HERE, f"{name}_scene.txt"), scene, fmt="%.6f")
            np.savetxt(os.path.join(HERE, f"{name}_truth.txt"), truth, fmt="%d")
            moved = np.sqrt((((y - y.mean(0)) - (x - x.mean(0))) ** 2).sum(1).mean()) / s
            print(f"{name}: {len(scene)} scene points, {np.sum(truth >= 0)}/{len(x)} model points "
                  f"have a partner; the warp moves points {moved:.2f} s RMS after centring")


if __name__ == "__main__":
    main()
