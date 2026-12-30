#!/usr/bin/env python3
"""Make the dragon rigid test data from the scans in data/dragon_stand.

The source is the Stanford dragon "stand" range data: 15 scans of the dragon
on a turntable, 24 degrees apart, with each scan's pose in
dragonStandRight.conf. For each scan this writes, into this folder:

  view_<deg>.txt  the scan downsampled on a 5 mm voxel grid (each occupied
                  voxel's centroid), x y z in metres, in the scan's own frame

and once:

  poses.txt       one row per scan: <deg> followed by the 16 entries, row by
                  row, of the 4x4 matrix taking world coordinates into that
                  scan's frame (the .conf pose as given)

A point p in view a's frame is at T_b * inverse(T_a) * p in view b's frame.

Usage: python3 make_dragon_data.py   (needs numpy; the output is committed)
"""
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SOURCE = os.path.normpath(os.path.join(HERE, "..", "..", "..", "data", "dragon_stand"))
VOXEL = 0.005  # metres


def quat_to_matrix(qx, qy, qz, qw):
    n = np.sqrt(qx * qx + qy * qy + qz * qz + qw * qw)
    x, y, z, w = qx / n, qy / n, qz / n, qw / n
    return np.array([
        [1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
        [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
        [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)],
    ])


def read_poses():
    """Returns {degrees: 4x4 matrix} from the .conf file's bmesh lines
    ("bmesh <file> tx ty tz qx qy qz qw")."""
    poses = {}
    with open(os.path.join(SOURCE, "dragonStandRight.conf")) as f:
        for line in f:
            w = line.split()
            if not w or w[0] != "bmesh":
                continue
            deg = int(w[1].split("_")[1].split(".")[0])
            t = np.array(w[2:5], float)
            T = np.eye(4)
            T[:3, :3] = quat_to_matrix(*map(float, w[5:9]))
            T[:3, 3] = t
            poses[deg] = T
    return poses


def voxel_downsample(x, size):
    keys = np.floor(x / size).astype(np.int64)
    _, inverse = np.unique(keys, axis=0, return_inverse=True)
    inverse = inverse.ravel()
    sums = np.zeros((inverse.max() + 1, 3))
    np.add.at(sums, inverse, x)
    return sums / np.bincount(inverse)[:, None]


def main():
    poses = read_poses()
    with open(os.path.join(HERE, "poses.txt"), "w") as f:
        for deg in sorted(poses):
            f.write(f"{deg} " + " ".join(f"{v:.10f}" for v in poses[deg].ravel()) + "\n")
    for deg in sorted(poses):
        x = np.loadtxt(os.path.join(SOURCE, f"dragonStandRight_{deg}.txt"))
        y = voxel_downsample(x, VOXEL)
        np.savetxt(os.path.join(HERE, f"view_{deg}.txt"), y, fmt="%.5f")
        print(f"view_{deg}: {len(x)} points -> {len(y)}")


if __name__ == "__main__":
    main()
