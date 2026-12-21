#!/usr/bin/env python3
"""Run rigid registration on many random draws of the road cases.

The committed cases are one random draw each at 30, 60 and 90 degrees. This
makes N fresh draws (seed 3000 + i, the same recipe as make_road.py) of each
degradation at every angle from 15 to 180 degrees in steps of 15, runs
gmmreg_demo's rigid method on them with the golden rigid settings
(golden/golden_cases.cc, WriteRigidConfig), and prints per angle and
degradation the median RMS (as a percentage of the road's scale), the worst
draw, and how many draws came within 10%. The tables in README.md come from
this script with --draws 10.

Usage (from this folder; needs numpy):
  python3 study_road.py --demo /path/to/gmmreg_demo [--draws 10] [--jobs 8]

--demo may be a command with arguments, e.g. a `docker run ... gmmreg_demo`
wrapper; it runs from a temporary folder inside this one, so the paths it
reads must resolve there too.
"""
import argparse
import os
import shlex
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import make_road as mr  # noqa: E402

ANGLES = list(range(15, 181, 15))
CONFIG = """[FILES]
model = "{model}"
scene = "{scene}"
transformed_model = "{out}"
[GMMREG_OPT]
normalize = 1
level = 4
sigma = [0.5, 0.2, 0.1, 0.05]
max_function_evals = [100, 100, 100, 100]
"""


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--demo", required=True, help="gmmreg_demo command")
    ap.add_argument("--draws", type=int, default=10)
    ap.add_argument("--jobs", type=int, default=os.cpu_count())
    args = ap.parse_args()

    x = np.loadtxt(mr.ROAD)
    s = np.sqrt(((x - x.mean(0)) ** 2).sum(1).mean())
    work = tempfile.mkdtemp(prefix="study_", dir=HERE)
    try:
        jobs = []
        for d in range(args.draws):
            rng = np.random.default_rng(3000 + d)
            for degrees in ANGLES:
                for kind in mr.DEGRADATIONS:
                    scene, truth = mr.make_case(x, degrees, kind, rng)
                    name = f"d{d}_{degrees}_{kind}"
                    np.savetxt(os.path.join(work, name + "_scene.txt"), scene, fmt="%.6f")
                    with open(os.path.join(work, name + ".toml"), "w") as f:
                        f.write(CONFIG.format(model=os.path.relpath(mr.ROAD, work),
                                              scene=name + "_scene.txt",
                                              out=name + "_out.txt"))
                    jobs.append((degrees, kind, name, scene, truth))

        def run(job):
            degrees, kind, name, scene, truth = job
            subprocess.run(shlex.split(args.demo) + [name + ".toml", "rigid"], cwd=work,
                           stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            try:
                out = np.loadtxt(os.path.join(work, name + "_out.txt"))
            except OSError:
                return degrees, kind, np.nan
            has = truth >= 0
            err = out[has] - scene[truth[has]]
            return degrees, kind, 100 * np.sqrt((err ** 2).sum(1).mean()) / s

        with ThreadPoolExecutor(args.jobs) as pool:
            results = list(pool.map(run, jobs))
    finally:
        shutil.rmtree(work)

    print(f"Rigid on {args.draws} draws per cell: median RMS [worst] (draws within 10%), "
          "in % of scale\n")
    print("| Rotation | " + " | ".join(mr.DEGRADATIONS) + " |")
    print("| --- |" + " --- |" * len(mr.DEGRADATIONS))
    for degrees in ANGLES:
        cells = []
        for kind in mr.DEGRADATIONS:
            v = np.array([r for a, k, r in results if a == degrees and k == kind])
            cells.append(f"{np.median(v):.1f} [{np.nanmax(v):.0f}] ({np.sum(v < 10)}/{len(v)})")
        print(f"| {degrees}° | " + " | ".join(cells) + " |")


if __name__ == "__main__":
    main()
