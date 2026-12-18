#!/usr/bin/env python3
"""Step 3: summarize seq_rigid3d results for the dragon stand experiment.

Reads summary.csv from each per-step results directory, converts
rot_error_deg to quaternion dot-product score, and prints grouped stats.

Score conversion: score = cos(rot_error_deg * pi / 360)
  (rot_error_deg is the geodesic angle θ; quaternion dot product = cos(θ/2))

Pairs are grouped by angular separation:
  step 1 + step 14  →  24° apart  (15 + 15 = 30 pairs)
  step 2 + step 13  →  48° apart
  step 3 + step 12  →  72° apart
  step 4 + step 11  →  96° apart

Usage
-----
    python summarize.py --results_dir /path/to/results
"""

import argparse
import csv
import os

import numpy as np

GROUPS = [
    (24,  [1, 14]),
    (48,  [2, 13]),
    (72,  [3, 12]),
    (96,  [4, 11]),
]


def load_errors(results_dir, step):
    csv_path = os.path.join(results_dir, f'step_{step}', 'summary.csv')
    errors = []
    with open(csv_path) as f:
        reader = csv.DictReader(f)
        for row in reader:
            val = row.get('rot_error_deg', '').strip()
            if val and val != 'nan':
                errors.append(float(val))
    return errors


def main():
    parser = argparse.ArgumentParser(
        description='Summarize dragon stand registration results.')
    parser.add_argument('--results_dir', required=True,
                        help='Directory containing step_N/ subdirectories')
    args = parser.parse_args()

    for deg, steps in GROUPS:
        errors = []
        for step in steps:
            errors.extend(load_errors(args.results_dir, step))

        if not errors:
            print(f'Pairs {deg}° apart: no data')
            continue

        err = np.array(errors)
        score = np.cos(err * np.pi / 360.0)

        print(f'Pairs {deg}° apart:')
        print(f'  score  <avg,min,max,median>: '
              f'{score.mean():.4f}, {score.min():.4f}, {score.max():.4f}, {np.median(score):.4f}')
        print(f'  high accuracy (>.99): {(score > 0.99).sum()} / {len(score)}')
        print(f'  error  <avg,min,max,median> (deg): '
              f'{err.mean():.2f}, {err.min():.2f}, {err.max():.2f}, {np.median(err):.2f}')
        print(f'  small errors (<3°): {(err < 3).sum()} / {len(err)}')


if __name__ == '__main__':
    main()
