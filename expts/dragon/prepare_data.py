#!/usr/bin/env python3
"""Step 1: extract per-frame downsampled point clouds and GT poses.

Reads the Stanford dragon stand dataset, voxel-downsamples each PLY frame,
and saves GT poses from dragonStandRight.conf as individual text files.

Outputs
-------
<output_dir>/pclouds/pcloud_NNNNN.txt   -- downsampled point cloud (N×3), 1-based 5-digit
<output_dir>/gt_poses/gt_pose_NNNNN.txt -- 4×4 homogeneous transform matrix, 1-based 5-digit

The conf file encodes each pose as [tx, ty, tz, qx, qy, qz, qw] (scalar
last: e.g. dragonStandRight_0 ends in qw = 0.99999946). The conf pose is the
inverse of the scan-to-world pose seq_rigid3d expects (it computes the
relative GT as T_tgt^-1 * T_src), so each pose is converted to a 4×4 matrix
and inverted before saving.

Usage
-----
    python prepare_data.py \\
        --data_dir  /path/to/dragon_stand \\
        --output_dir /path/to/output \\
        [--voxel_size 0.005] \\
        [--overwrite]
"""

import argparse
import os
import sys

import numpy as np
import open3d as o3d
from scipy.spatial.transform import Rotation

NUM_VIEWS = 15
DEGREE_STEP = 24


def parse_gt_poses(data_dir):
    """Parse dragonStandRight.conf → {0-based index: [tx,ty,tz,qx,qy,qz,qw]}."""
    conf = os.path.join(data_dir, 'dragonStandRight.conf')
    poses = {}
    for line in open(conf).read().splitlines()[2:]:
        words = line.split()
        basename = words[1][:-4]
        k = int(os.path.basename(basename).split('_')[1])
        poses[k // DEGREE_STEP] = [float(x) for x in words[2:]]
    return poses


def pose7_to_matrix4x4(param):
    """Convert [tx, ty, tz, qx, qy, qz, qw] to a 4×4 homogeneous matrix."""
    tx, ty, tz, qx, qy, qz, qw = param
    R = Rotation.from_quat([qx, qy, qz, qw]).as_matrix()
    M = np.eye(4)
    M[:3, :3] = R
    M[:3,  3] = [tx, ty, tz]
    return M


def save_gt_poses(poses, gt_dir, overwrite=False):
    """Write per-frame GT pose files as 4×4 matrices. Returns count written."""
    os.makedirs(gt_dir, exist_ok=True)
    n_written = 0
    for idx, param in poses.items():
        frame_no = idx + 1  # 1-based to match seq_rigid3d convention
        path = os.path.join(gt_dir, f'gt_pose_{frame_no:05d}.txt')
        if not overwrite and os.path.exists(path):
            continue
        # Invert: conf poses are world-to-scan; seq_rigid3d wants scan-to-world.
        np.savetxt(path, np.linalg.inv(pose7_to_matrix4x4(param)), fmt='%.10f')
        n_written += 1
    return n_written


def main():
    parser = argparse.ArgumentParser(
        description='Prepare downsampled point clouds and GT poses from the dragon stand dataset.')
    parser.add_argument('--data_dir', required=True,
                        help='Dragon stand dataset root (PLY files + dragonStandRight.conf)')
    parser.add_argument('--output_dir', required=True,
                        help='Destination for pclouds/ and gt_poses/ subdirectories')
    parser.add_argument('--voxel_size', type=float, default=0.005,
                        help='Voxel down-sample size in metres (default: 0.005)')
    parser.add_argument('--overwrite', action='store_true',
                        help='Re-process frames even if output files already exist')
    args = parser.parse_args()

    pcloud_dir = os.path.join(args.output_dir, 'pclouds')
    gt_dir = os.path.join(args.output_dir, 'gt_poses')
    os.makedirs(pcloud_dir, exist_ok=True)

    # GT poses
    print(f'Parsing GT poses: {os.path.join(args.data_dir, "dragonStandRight.conf")}')
    poses = parse_gt_poses(args.data_dir)
    n_gt_written = save_gt_poses(poses, gt_dir, overwrite=args.overwrite)
    n_gt_skipped = len(poses) - n_gt_written
    print(f'GT poses: wrote={n_gt_written}  skipped={n_gt_skipped}  → {gt_dir}')

    # Point clouds
    n_saved = n_skipped = n_failed = 0
    for idx in range(NUM_VIEWS):
        k = idx * DEGREE_STEP
        frame_no = idx + 1  # 1-based to match seq_rigid3d convention
        out_path = os.path.join(pcloud_dir, f'pcloud_{frame_no:05d}.txt')
        if not args.overwrite and os.path.exists(out_path):
            n_skipped += 1
            continue
        ply = os.path.join(args.data_dir, f'dragonStandRight_{k}.ply')
        pcd = o3d.io.read_point_cloud(ply)
        if not pcd.has_points():
            print(f'  WARNING: could not read {ply}', file=sys.stderr)
            n_failed += 1
            continue
        pts = np.asarray(pcd.voxel_down_sample(voxel_size=args.voxel_size).points)
        np.savetxt(out_path, pts, fmt='%.6f')
        n_saved += 1
        print(f'  frame {frame_no:2d} (k={k:3d})  ({pts.shape[0]:5d} points)')

    print(f'\nDone.  saved={n_saved}  skipped={n_skipped}  failed={n_failed}')
    print(f'Output directory: {args.output_dir}')


if __name__ == '__main__':
    main()
