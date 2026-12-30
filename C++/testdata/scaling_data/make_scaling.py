#!/usr/bin/env python3
"""Make large synthetic 3D cases with ground truth, for timing at scale.

The shape is a closed surface: a sphere with smooth random bumps of the
radius, sampled at N nearly even points (a Fibonacci spiral). Each case
applies one smooth warp, with the settings of
../synthetic_data/make_synthetic.py (an affine map near a rotation plus 4
Gaussian bumps), and shuffles the scene's rows; there is no other
degradation. The warp is defined on the continuous surface, so it is the
same at every N. For each size N this writes, into this folder:

  blob_<N>_model.txt  the model: the bumpy sphere, N points
  blob_<N>_scene.txt  the scene: the warped model, rows shuffled
  blob_<N>_truth.txt  for each model point, its row in the scene
  blob_<N>_normals.txt  for each scene point, the unit normal of the warped
                      surface there (for scoring the error off the surface)
  blob_<N>_ctrl.txt   control points: a 5 x 5 x 5 grid over the model's
                      bounding box

These files are not committed: they are large, and only bench_golden's
`scaling` group uses them. The shape and the warp don't depend on N, so the
cases differ only in how densely they sample the same problem.

Usage: python3 make_scaling.py [--sizes 1000,5000,20000]   (needs numpy)
"""
import argparse
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "synthetic_data"))
import make_synthetic as ms  # noqa: E402

SEED = 20261222
BUMPS = 12            # random bumps of the radius
BUMP_WIDTH = 0.5      # radians (standard deviation)
BUMP_HEIGHT = 0.25    # x radius (standard deviation)
GRID = 5              # control points per axis


def sphere_points(n):
    """N nearly even unit vectors (Fibonacci spiral)."""
    i = np.arange(n) + 0.5
    z = 1 - 2 * i / n
    r = np.sqrt(1 - z * z)
    phi = np.pi * (1 + 5 ** 0.5) * i
    return np.c_[r * np.cos(phi), r * np.sin(phi), z]


def bumpy_radius(u, centres, heights):
    """1 plus Gaussian bumps in the angle between u and each centre."""
    angle = np.arccos(np.clip(u @ centres.T, -1, 1))
    return 1 + (np.exp(-angle ** 2 / (2 * BUMP_WIDTH ** 2)) * heights).sum(1)


def warp(x, centre, s, A, bump_centres, bump_shifts):
    """Affine map about `centre`, plus Gaussian bumps, sized by the scale s."""
    c = x - centre
    y = c @ A.T
    for p, a in zip(bump_centres - centre, bump_shifts):
        y += np.exp(-((c - p) ** 2).sum(1) / (2 * (ms.BUMP_WIDTH * s) ** 2))[:, None] * a
    return y + centre


def tangents(u):
    """Two unit vectors tangent to the unit sphere at each row of u."""
    a = np.where(np.abs(u[:, :1]) < 0.9, [[1.0, 0, 0]], [[0, 1.0, 0]])
    t1 = np.cross(u, a)
    t1 /= np.linalg.norm(t1, axis=1, keepdims=True)
    return t1, np.cross(u, t1)


def grid(x):
    lo, hi = x.min(0), x.max(0)
    axes = [np.linspace(lo[k], hi[k], GRID) for k in range(3)]
    return np.stack(np.meshgrid(*axes, indexing="ij"), -1).reshape(-1, 3)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--sizes", default="1000,5000,20000")
    args = ap.parse_args()

    rng = np.random.default_rng(SEED)
    centres = rng.normal(size=(BUMPS, 3))
    centres /= np.linalg.norm(centres, axis=1, keepdims=True)
    heights = rng.normal(0, BUMP_HEIGHT, BUMPS)

    def surface(u):
        return u * bumpy_radius(u, centres, heights)[:, None]

    # The warp, fixed once: its centre and scale come from a dense sample of
    # the surface, and its bumps sit at random points of the surface.
    dense = surface(sphere_points(200000))
    centre = dense.mean(0)
    s = np.sqrt(((dense - centre) ** 2).sum(1).mean())
    A = ms.rotation(rng, 3) @ (np.diag(rng.uniform(*ms.SCALE_RANGE, 3))
                               + rng.uniform(-ms.SHEAR, ms.SHEAR, (3, 3)) * (1 - np.eye(3)))
    u = rng.normal(size=(ms.BUMPS, 3))
    bump_centres = surface(u / np.linalg.norm(u, axis=1, keepdims=True))
    bump_shifts = rng.normal(0, ms.BUMP_AMPLITUDE * s, (ms.BUMPS, 3))

    for n in [int(v) for v in args.sizes.split(",")]:
        u = sphere_points(n)
        x = surface(u)

        def warped(v):
            return warp(surface(v / np.linalg.norm(v, axis=1, keepdims=True)), centre, s, A,
                        bump_centres, bump_shifts)

        y = warp(x, centre, s, A, bump_centres, bump_shifts)
        # Normals of the warped surface, from central differences along two
        # tangent directions, pointing away from the centre.
        t1, t2 = tangents(u)
        h = 1e-5
        normal = np.cross(warped(u + h * t1) - warped(u - h * t1),
                          warped(u + h * t2) - warped(u - h * t2))
        normal /= np.linalg.norm(normal, axis=1, keepdims=True)
        normal *= np.sign(((y - y.mean(0)) * normal).sum(1, keepdims=True))
        order = np.random.default_rng(n).permutation(n)
        truth = np.empty(n, int)
        truth[order] = np.arange(n)
        name = os.path.join(HERE, f"blob_{n}")
        np.savetxt(name + "_model.txt", x, fmt="%.6f")
        np.savetxt(name + "_scene.txt", y[order], fmt="%.6f")
        np.savetxt(name + "_truth.txt", truth, fmt="%d")
        np.savetxt(name + "_normals.txt", normal[order], fmt="%.6f")
        np.savetxt(name + "_ctrl.txt", grid(x), fmt="%.6f")
        print(f"blob_{n}: {n} points")


if __name__ == "__main__":
    main()
