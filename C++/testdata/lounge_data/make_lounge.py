#!/usr/bin/env python3
"""Make the lounge rigid test data from the Stanford lounge RGB-D sequence.

The source is the lounge dataset of Choi, Zhou and Koltun
(http://qianyi.info/scenedata.html): 3000 depth frames (depth/000001.png ...,
16-bit, millimetres) and lounge_trajectory.log, the camera pose of each frame
(4x4, camera to world). The repository keeps it in data/lounge; only the
trajectory is committed there, the depth images come from
LoungeRGBDImages.zip (download: see README.md).

Each depth frame becomes a point cloud (x y z in metres, camera frame, with
the dataset's intrinsics fx = fy = 525, cx = 319.5, cy = 239.5), downsampled
on a 0.065 m voxel grid the way Open3D's voxel_down_sample does it (grid
origin half a voxel below the cloud's minimum, each occupied voxel's
centroid). This is the preparation behind docs/lounge_results.md and
expts/lounge, and it reproduces expts/lounge/prepare_data.py's frames to
within 0.001 mm without needing Open3D.

  python3 make_lounge.py           writes the committed subset into this
                                   folder: frame_<n>.txt for the frames of
                                   SUBSET_PAIRS, and poses.txt for them
  python3 make_lounge.py --all     writes all 3000 frames and their poses
                                   into all/ (not committed, about 150 MB),
                                   for bench_golden's lounge groups

poses.txt: one row per frame: <n> followed by the 16 entries, row by row,
of the camera-to-world pose. A point p in frame a is at
inverse(P_b) * P_a * p in frame b.

Options: --data_dir (default ../../../data/lounge). Needs numpy and Pillow.
"""
import argparse
import os

import numpy as np
from PIL import Image

HERE = os.path.dirname(os.path.abspath(__file__))
FX = FY = 525.0
CX, CY = 319.5, 239.5
VOXEL = 0.065
NUM_FRAMES = 3000
STEP = 5
# Pairs (n, n + 5), spread over the sequence.
SUBSET_PAIRS = [(n, n + STEP) for n in range(1, NUM_FRAMES, 400)]


def read_poses(data_dir):
    lines = open(os.path.join(data_dir, "lounge_trajectory.log")).read().split("\n")
    return {i + 1: np.array(" ".join(lines[5 * i + 1:5 * i + 5]).split(), float).reshape(4, 4)
            for i in range(NUM_FRAMES)}


def depth_to_points(path):
    d = np.array(Image.open(path)).astype(np.float64)
    v, u = np.nonzero(d > 0)
    z = d[v, u] / 1000.0
    return np.column_stack([(u - CX) * z / FX, (v - CY) * z / FY, z])


def voxel_downsample(x, size):
    lo = x.min(axis=0) - 0.5 * size
    keys = np.floor((x - lo) / size).astype(np.int64)
    _, inverse = np.unique(keys, axis=0, return_inverse=True)
    inverse = inverse.ravel()
    sums = np.zeros((inverse.max() + 1, 3))
    np.add.at(sums, inverse, x)
    return sums / np.bincount(inverse)[:, None]


def write(frames, poses, data_dir, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, "poses.txt"), "w") as f:
        for n in frames:
            f.write(f"{n} " + " ".join(f"{v:.10f}" for v in poses[n].ravel()) + "\n")
    for n in frames:
        pts = voxel_downsample(depth_to_points(os.path.join(data_dir, "depth", f"{n:06d}.png")),
                               VOXEL)
        np.savetxt(os.path.join(out_dir, f"frame_{n:05d}.txt"), pts, fmt="%.5f")
        if n % 500 == 0 or len(frames) < 50:
            print(f"frame {n}: {len(pts)} points")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--data_dir", default=os.path.join(HERE, "..", "..", "..", "data", "lounge"))
    ap.add_argument("--all", action="store_true", help="write all frames into all/")
    args = ap.parse_args()
    poses = read_poses(args.data_dir)
    if args.all:
        write(range(1, NUM_FRAMES + 1), poses, args.data_dir, os.path.join(HERE, "all"))
    else:
        frames = sorted({n for pair in SUBSET_PAIRS for n in pair})
        write(frames, poses, args.data_dir, HERE)


if __name__ == "__main__":
    main()
