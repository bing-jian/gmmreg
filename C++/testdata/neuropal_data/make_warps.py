#!/usr/bin/env python3
"""Make within-worm test cases: a worm's neurons under a known smooth warp.

For each worm in WORMS, writes into warps/:
  <worm>_warp.txt        the warped neurons, x y z in micrometres, in shuffled order
  <worm>_warp_truth.txt  for each neuron of <worm>.txt, its row in <worm>_warp.txt

The warp models a worm bending and deforming between two moments of a
recording: a bend of the head in the x-y plane, plus a smooth random
displacement (a sum of Gaussian bumps), plus 0.5 um of independent jitter
per neuron for segmentation error. Rows are shuffled so a method can't
rely on the order.

Usage: python3 make_warps.py   (needs numpy; the output is committed, so
this only needs rerunning to change the cases)
"""
import os

import numpy as np

WORMS = ["sub-38-YAaDV", "sub-55-YAaDV", "sub-7-YAaLR", "sub-70-YAaLR"]
SEED = 20261219

BEND_DEG = (10, 20)   # total bend over the head, uniform in this range
BUMPS = 6             # Gaussian bumps in the random displacement
BUMP_WIDTH = 40.0     # um (standard deviation)
BUMP_AMPLITUDE = 6.0  # um (standard deviation of each bump's displacement)
JITTER = 0.5          # um (standard deviation, per coordinate)


def bend(c, degrees):
    """Bends centred points along x: the head axis turns by `degrees` in total,
    as an arc of constant curvature in the x-y plane."""
    length = np.ptp(c[:, 0])
    kappa = np.radians(degrees) / length
    s = c[:, 0] - c[:, 0].min()                 # arc length along the axis
    theta = kappa * s
    r = 1.0 / kappa
    out = c.copy()
    # A point at offset y from the axis moves onto the arc at radius r - y.
    out[:, 0] = c[:, 0].min() + (r - c[:, 1]) * np.sin(theta)
    out[:, 1] = r - (r - c[:, 1]) * np.cos(theta)
    return out


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    out_dir = os.path.join(here, "warps")
    os.makedirs(out_dir, exist_ok=True)
    rng = np.random.default_rng(SEED)
    for worm in WORMS:
        x = np.loadtxt(os.path.join(here, f"{worm}.txt"))
        centre = x.mean(0)
        c = x - centre
        y = bend(c, rng.uniform(*BEND_DEG))
        bump_centres = c[rng.choice(len(c), BUMPS, replace=False)]
        amplitudes = rng.normal(0, BUMP_AMPLITUDE, (BUMPS, 3))
        for p, a in zip(bump_centres, amplitudes):
            y += np.exp(-((c - p) ** 2).sum(1) / (2 * BUMP_WIDTH ** 2))[:, None] * a
        y += rng.normal(0, JITTER, y.shape)
        y += centre - y.mean(0)                   # same centroid as the worm
        order = rng.permutation(len(y))           # row k of the output is neuron order[k]
        truth = np.argsort(order)                 # neuron i is at output row truth[i]
        np.savetxt(os.path.join(out_dir, f"{worm}_warp.txt"), y[order], fmt="%.4f")
        np.savetxt(os.path.join(out_dir, f"{worm}_warp_truth.txt"), truth, fmt="%d")
        moved = (y - y.mean(0)) - c
        print(f"{worm}: warp moves neurons {np.sqrt((moved ** 2).sum(1).mean()):.1f} um RMS "
              f"(after centring)")


if __name__ == "__main__":
    main()
