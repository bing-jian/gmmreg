#!/usr/bin/env python3
"""Make the bunny rigid test data from the Stanford bunny range scans.

The source is bunny.tar.gz from the Stanford 3D Scanning Repository
(http://graphics.stanford.edu/pub/3Dscanrep/bunny.tar.gz, sha256
a5720bd96d158df403d153381b8411a727a1d73cff2f33dc9b212d6f75455b84). Its
bunny/data folder holds six turntable scans (bun000, bun045, bun090, bun180,
bun270, bun315) as ASCII .ply range images, and bun.conf with each scan's
pose. For each scan this writes, into this folder:

  <scan>.txt     the scan downsampled on a 3 mm voxel grid (each occupied
                 voxel's centroid), x y z in metres, in the scan's own frame

and once:

  poses.txt      one row per scan: <scan> followed by the 16 entries, row by
                 row, of the 4x4 matrix taking world coordinates into that
                 scan's frame (the same convention as dragon_data/poses.txt)
  outliers.txt   points drawn uniformly (fixed seed) inside the bounding box
                 of bun000.txt, as many as bun000.txt has: the first k rows
                 give a model that is k / (n + k) outliers, up to 50%

A point p in scan a's frame is at T_b * inverse(T_a) * p in scan b's frame.

bun.conf lines are "bmesh <file> tx ty tz qx qy qz qw". The pose that
brings a scan into the world frame is x -> R^T x + t, where R is the usual
rotation matrix of (qx, qy, qz, qw): the transpose (the conjugate
quaternion) is what makes neighbouring scans meet. With it, bun000 and
bun045 meet with a median gap of 0.3 mm at full resolution, and a trimmed
ICP refinement moves each neighbouring pair by at most 0.35 degrees and
0.4 mm. With R itself they are centimetres apart.

Usage: python3 make_bunny_data.py <bunny/data folder>
       (needs numpy; the output is committed)
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SCANS = ["bun000", "bun045", "bun090", "bun180", "bun270", "bun315"]
VOXEL = 0.003  # metres
SEED = 2011


def quat_to_matrix(qx, qy, qz, qw):
    n = np.sqrt(qx * qx + qy * qy + qz * qz + qw * qw)
    x, y, z, w = qx / n, qy / n, qz / n, qw / n
    return np.array([
        [1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
        [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
        [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)],
    ])


def read_poses(source):
    """Returns {scan: 4x4 matrix taking world coordinates into the scan's
    frame}, from bun.conf (see the module docstring for the convention)."""
    poses = {}
    with open(os.path.join(source, "bun.conf")) as f:
        for line in f:
            w = line.split()
            if not w or w[0] != "bmesh":
                continue
            scan = os.path.splitext(w[1])[0]
            if scan not in SCANS:
                continue
            to_world = np.eye(4)
            to_world[:3, :3] = quat_to_matrix(*map(float, w[5:9])).T
            to_world[:3, 3] = np.array(w[2:5], float)
            poses[scan] = np.linalg.inv(to_world)
    return poses


def read_ply_vertices(path):
    """The x y z of each vertex of an ASCII .ply file."""
    with open(path) as f:
        n = None
        for line in f:
            w = line.split()
            if w[:2] == ["element", "vertex"]:
                n = int(w[2])
            if w and w[0] == "end_header":
                break
        return np.array([[float(v) for v in next(f).split()[:3]] for _ in range(n)])


def voxel_downsample(x, size):
    keys = np.floor(x / size).astype(np.int64)
    _, inverse = np.unique(keys, axis=0, return_inverse=True)
    inverse = inverse.ravel()
    sums = np.zeros((inverse.max() + 1, 3))
    np.add.at(sums, inverse, x)
    return sums / np.bincount(inverse)[:, None]


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    source = sys.argv[1]
    poses = read_poses(source)
    with open(os.path.join(HERE, "poses.txt"), "w") as f:
        for scan in SCANS:
            f.write(f"{scan} " + " ".join(f"{v:.10f}" for v in poses[scan].ravel()) + "\n")
    for scan in SCANS:
        x = read_ply_vertices(os.path.join(source, scan + ".ply"))
        y = voxel_downsample(x, VOXEL)
        np.savetxt(os.path.join(HERE, scan + ".txt"), y, fmt="%.5f")
        print(f"{scan}: {len(x)} points -> {len(y)}")
        if scan == "bun000":
            lo, hi = y.min(axis=0), y.max(axis=0)
            rng = np.random.default_rng(SEED)
            outliers = lo + (hi - lo) * rng.random((len(y), 3))
            np.savetxt(os.path.join(HERE, "outliers.txt"), outliers, fmt="%.5f")
            print(f"outliers: {len(outliers)} points in the bounding box of bun000")


if __name__ == "__main__":
    main()
