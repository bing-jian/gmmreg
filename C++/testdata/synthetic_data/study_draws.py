#!/usr/bin/env python3
"""Run every method on many random draws of the synthetic cases.

The committed cases are one random draw each, and one draw can be lucky or
unlucky. This makes N fresh draws of each shape and degradation (warp seed
1000 + i, degradation seed 2000 + i, the same recipe as make_synthetic.py),
runs each method on them with gmmreg_demo, and prints the median RMS (as a
percentage of the model's scale), the worst draw, and the median ID
accuracy. The findings in README.md come from this script with --draws 10.

Usage (from this folder; needs numpy):
  python3 study_draws.py --demo /path/to/gmmreg_demo [--draws 10] [--jobs 8]
                         [--schedule golden|initial]

--schedule golden (default) uses the golden cases' settings
(golden/golden_cases.cc): sigma 0.3, 0.2, 0.1, 0.05 and lambda 0.001 for
TPS, 0 for the others. initial uses the settings the golden cases started
from (sigma 0.5, 0.1, 0.02, lambda 0), for comparison.
--demo may be a command with arguments, e.g. a `docker run ... gmmreg_demo`
wrapper; it runs from a temporary folder inside this one, so the paths it
reads must resolve there too.
"""
import argparse
import os
import shlex
import shutil
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor

import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import make_synthetic as ms  # noqa: E402
METHODS = ["rigid", "tps_l2", "tps_kc", "grbf_l2", "grbf_kc", "em_tps", "em_grbf"]
SCHEDULES = {
    "golden": """level = 4
sigma = [0.3, 0.2, 0.1, 0.05]
lambda = [{lam}, {lam}, {lam}, {lam}]
fix_affine = [0, 0, 0, 0]
max_function_evals = [100, 200, 300, 400]
""",
    "initial": """level = 3
sigma = [0.5, 0.1, 0.02]
lambda = [0, 0, 0]
fix_affine = [0, 0, 0]
max_function_evals = [100, 100, 200]
""",
}


def golden_lambda(method):
    """As GoldenLambda in golden/golden_cases.cc."""
    return 0.001 if method.startswith("tps_") else 0
EM = """[GMMREG_EM]
normalize = 1
outliers = 1
sigma = 0.5
beta = 1
lambda = 1
anneal = 0.97
tol = 1e-18
emtol = 1e-15
max_iter = 80
max_em_iter = 8
"""


def make_draw(x, kind, seed):
    """The scene and truth for draw `seed` (same recipe as make_synthetic.py)."""
    y, s = ms.warp(x, np.random.default_rng(1000 + seed))
    rng = np.random.default_rng(2000 + seed)
    scene, source = ms.degrade(y, kind, s, rng)
    order = rng.permutation(len(scene))
    scene, source = scene[order], source[order]
    truth = -np.ones(len(x), int)
    truth[source[source >= 0]] = np.flatnonzero(source >= 0)
    return scene, truth


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--demo", required=True, help="gmmreg_demo command")
    ap.add_argument("--draws", type=int, default=10)
    ap.add_argument("--jobs", type=int, default=os.cpu_count())
    ap.add_argument("--schedule", choices=SCHEDULES, default="golden")
    args = ap.parse_args()

    work = tempfile.mkdtemp(prefix="study_", dir=HERE)
    try:
        jobs, cases = [], {}
        for shape, path in ms.SHAPES.items():
            x = np.loadtxt(path)
            scale = np.sqrt(((x - x.mean(0)) ** 2).sum(1).mean())
            for kind in ms.DEGRADATIONS:
                for i in range(args.draws):
                    name = f"{shape}_{kind}_{i}"
                    scene, truth = make_draw(x, kind, i)
                    np.savetxt(os.path.join(work, name + "_scene.txt"), scene, fmt="%.6f")
                    cases[name] = (scene, truth, scale)
                    for m in METHODS:
                        cfg = os.path.join(work, f"{name}__{m}.toml")
                        with open(cfg, "w") as f:
                            f.write(f'[FILES]\nmodel = "{os.path.relpath(path, work)}"\n'
                                    f'scene = "{name}_scene.txt"\n'
                                    f'transformed_model = "{name}__{m}_out.txt"\n'
                                    f"[GMMREG_OPT]\nnormalize = 1\n"
                                    + SCHEDULES[args.schedule].format(lam=golden_lambda(m))
                                    + EM)
                        jobs.append((name, m))

        def run(job):
            name, m = job
            subprocess.run(shlex.split(args.demo) + [f"{name}__{m}.toml", m], cwd=work,
                           check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

        with ThreadPoolExecutor(args.jobs) as pool:
            list(pool.map(run, jobs))

        results = {}
        for (name, m) in jobs:
            scene, truth, scale = cases[name]
            t = np.loadtxt(os.path.join(work, f"{name}__{m}_out.txt"))
            has = truth >= 0
            d2 = ((t[:, None, :] - scene[None, :, :]) ** 2).sum(2)
            rms = 100 * np.sqrt(d2[has, truth[has]].mean()) / scale
            acc = 100 * np.mean(d2[has].argmin(1) == truth[has])
            results[name, m] = (rms, acc)
    finally:
        shutil.rmtree(work)

    print(f"{args.draws} draws per case, schedule {args.schedule}. Each cell: median RMS "
          "(% of scale) [worst draw] / median ID accuracy (%).\n")
    print("| Case | " + " | ".join(METHODS) + " |")
    print("| --- " * (len(METHODS) + 1) + "|")
    for shape in ms.SHAPES:
        for kind in ms.DEGRADATIONS:
            cells = []
            for m in METHODS:
                r = np.array([results[f"{shape}_{kind}_{i}", m] for i in range(args.draws)])
                cells.append(f"{np.median(r[:, 0]):.1f} [{r[:, 0].max():.0f}] / "
                             f"{np.median(r[:, 1]):.0f}")
            print(f"| {shape} {kind} | " + " | ".join(cells) + " |")


if __name__ == "__main__":
    main()
