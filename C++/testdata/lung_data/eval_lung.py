#!/usr/bin/env python3
"""Register the lung cases with gmmreg_demo and score them on the landmarks.

  python3 eval_lung.py --split val  --methods em_grbf,tps_l2
  python3 eval_lung.py --split test --methods tps_l2 --csv results.csv

Scan 1's cloud (the model) is registered to scan 2's (the scene). The fitted
deformation then moves scan 1's landmarks, and the error (TRE) is their
distance to scan 2's landmarks, in mm, as in the dataset's own evaluation.
Statistics are over all landmarks of the split.

The landmarks are not cloud points, and gmmreg_demo only outputs the moved
cloud, so this script rebuilds the deformation at any point. For every case it
checks that the rebuilt deformation moves the cloud as gmmreg_demo did.

Choose settings on the validation cases; the test cases are for reporting.
--set changes a setting of the method, e.g. --set sigma=0.2,0.1 --set beta=1.

Needs numpy, scipy and the output of make_lung.py. --docker runs gmmreg_demo
in the gmmreg-builder image, for systems with a glibc older than 2.38.
"""
import argparse
import csv
import json
import os
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist

HERE = os.path.dirname(os.path.abspath(__file__))
IMAGE = "ghcr.io/bing-jian/gmmreg-builder:latest"
SPLITS = {
    "test": range(104, 114),
    "val": [2, 8, 54, 55, 56, 94, 97, *range(114, 124)],
}
# Chosen on the validation cases (see README.md).
_L2 = {"normalize": 1, "sigma": [0.2, 0.1, 0.05], "lambda": [1e-3, 3e-4, 1e-4],
       "max_function_evals": [100, 100, 200]}
_EM = {"normalize": 1, "outliers": 1, "beta": 1.25, "tol": 1e-5, "emtol": 1e-5, "max_iter": 50,
       "max_em_iter": 1}
SETTINGS = {
    "em_grbf": {**_EM, "sigma": 0.2, "lambda": 100, "anneal": 0.95},
    "em_tps": {**_EM, "sigma": 0.15, "lambda": 10, "anneal": 0.96},
    "tps_l2": _L2,
    "tps_kc": _L2,
    "grbf_l2": {**_L2, "beta": 1},
    "grbf_kc": {**_L2, "beta": 1},
}
OUTPUT_TOLERANCE_MM = 1e-3


def thin(points, spacing, seed):
    """Points more than `spacing` apart: keeps points in random order, dropping their neighbors."""
    if spacing <= 0:
        return points
    near = cKDTree(points).query_ball_point(points, spacing)
    alive, keep = np.ones(len(points), bool), []
    for i in np.random.default_rng(seed).permutation(len(points)):
        if alive[i]:
            keep.append(i)
            alive[near[i]] = False
    return points[np.sort(keep)]


def control_points(model, count):
    """`count` model points spread evenly (farthest point sampling)."""
    chosen = [int(np.argmin(((model - model.mean(0)) ** 2).sum(1)))]
    distance = ((model - model[chosen[0]]) ** 2).sum(1)
    while len(chosen) < min(count, len(model)):
        chosen.append(int(np.argmax(distance)))
        distance = np.minimum(distance, ((model - model[chosen[-1]]) ** 2).sum(1))
    return model[chosen]


def config_text(method, settings):
    settings = dict(settings)
    if method.startswith("em_"):
        section = "GMMREG_EM"
    else:
        section = "GMMREG_OPT"
        settings["level"] = len(settings["sigma"])
        if method.startswith("tps_"):
            settings.setdefault("fix_affine", [0] * settings["level"])
    lines = ["[FILES]", 'model = "model.txt"', 'scene = "scene.txt"', 'ctrl_pts = "ctrl_pts.txt"',
             'transformed_model = "transformed_model.txt"', 'output_json = "output.json"',
             f"[{section}]"]
    return "\n".join(lines + [f"{k} = {json.dumps(v)}" for k, v in settings.items()]) + "\n"


class Deformation:
    """The deformation fitted by gmmreg_demo, at any point."""

    def __init__(self, method, settings, model, scene, ctrl, params, moved):
        self.normalize = settings["normalize"]
        self.model_frame, self.scene_frame = self._frame(model), self._frame(scene)
        # gmmreg normalizes the control points by their own mean and scale, not
        # the model's.
        self.ctrl = self._enter(ctrl, self._frame(ctrl))
        self.beta = settings.get("beta")
        self.gaussian = method.endswith("grbf") or method.startswith("grbf_")
        if self.gaussian:  # x + G(x, ctrl) W, with W the parameters
            self.weights = np.asarray(params).reshape(len(ctrl), -1)
            return
        # A thin-plate spline: [1 x] A + U(x, ctrl) N V, where the columns of N
        # span the null space of [1 ctrl]'. gmmreg's own N depends on its QR
        # code, so solve for A and V from the points it moved (far more points
        # than unknowns) instead of reading its parameters.
        n, d = self.ctrl.shape
        q, _ = np.linalg.qr(np.column_stack([np.ones(n), self.ctrl]), mode="complete")
        self.null = q[:, d + 1:]
        target = self._enter(moved, self.scene_frame)
        basis = self._spline_basis(self._enter(model, self.model_frame))
        self.weights = np.linalg.lstsq(basis, target, rcond=None)[0]

    def _frame(self, points):
        if not self.normalize:
            return np.zeros(points.shape[1]), 1.0
        center = points.mean(0)
        return center, np.sqrt(((points - center) ** 2).sum() / len(points))

    @staticmethod
    def _enter(points, frame):
        return (points - frame[0]) / frame[1]

    def _spline_basis(self, x):
        return np.column_stack([np.ones(len(x)), x, -cdist(x, self.ctrl) @ self.null])

    def __call__(self, points):
        x = self._enter(points, self.model_frame)
        if self.gaussian:
            y = x + np.exp(-cdist(x, self.ctrl, "sqeuclidean") / (2 * self.beta ** 2)) @ self.weights
        else:
            y = self._spline_basis(x) @ self.weights
        return y * self.scene_frame[1] + self.scene_frame[0]


def register(args, method, settings, case):
    """Returns the landmark errors before and after, the time in s, and the levels skipped."""
    def load(role):
        return np.loadtxt(os.path.join(args.data_dir, f"{case:03d}_{role}.txt"))

    model, scene, landmarks = load("model"), load("scene"), load("landmarks")
    # The L2 and KC costs compare point densities, and the two scans sample the
    # large vessels very differently.
    start = time.perf_counter()
    model, scene = (thin(points, args.spacing, args.seed) for points in (model, scene))
    thinning_seconds = time.perf_counter() - start
    ctrl = control_points(model, args.ctrl_pts)
    with tempfile.TemporaryDirectory(prefix="lung-") as work:
        for name, points in (("model", model), ("scene", scene), ("ctrl_pts", ctrl)):
            np.savetxt(os.path.join(work, name + ".txt"), points, "%.17g")
        with open(os.path.join(work, "config.toml"), "w") as f:
            f.write(config_text(method, settings))
        demo = os.path.abspath(args.demo)
        command = [demo, "config.toml", method]
        env = {**os.environ, "OMP_NUM_THREADS": str(args.threads)}
        if args.docker:
            command = ["docker", "run", "--rm", "--network", "none", "-e", "OMP_NUM_THREADS",
                       "--user", f"{os.getuid()}:{os.getgid()}",
                       "--mount", f"type=bind,source={demo},target=/gmmreg_demo,readonly",
                       "--mount", f"type=bind,source={work},target=/job", "-w", "/job",
                       IMAGE, "/gmmreg_demo", "config.toml", method]
        run = subprocess.run(command, cwd=work, env=env, stdout=subprocess.PIPE,
                             stderr=subprocess.STDOUT, text=True)
        if run.returncode != 0:
            raise SystemExit(f"case {case}: gmmreg_demo failed:\n{run.stdout[-2000:]}")
        with open(os.path.join(work, "output.json")) as f:
            output = json.load(f)
    moved = np.array(output["transformed_model"])
    deform = Deformation(method, settings, model, scene, ctrl, output["params"], moved)
    gap = np.abs(deform(model) - moved).max()
    if not gap < OUTPUT_TOLERANCE_MM:
        raise SystemExit(f"case {case}: the rebuilt deformation is {gap:.3g} mm off gmmreg's output")
    before = np.linalg.norm(landmarks[:, :3] - landmarks[:, 3:], axis=1)
    after = np.linalg.norm(deform(landmarks[:, :3]) - landmarks[:, 3:], axis=1)
    seconds = (output["elapsed_time_in_ms"] + output["initialization_time_in_ms"]) / 1000
    seconds += thinning_seconds
    # The TPS methods print a line per finished level (GRBF does not). gmmreg_demo
    # skips the finer levels if a coarse one converges before its evaluation
    # limit, and still reports success.
    skipped = None  # unknown
    if method.startswith("tps_"):
        skipped = len(settings["sigma"]) - run.stdout.count("Cost function minimized")
    return before, after, seconds, skipped


def parse_setting(text):
    key, _, value = text.partition("=")
    try:
        numbers = [json.loads(v) for v in value.split(",")]
    except ValueError:
        raise argparse.ArgumentTypeError(f"'{text}' is not key=number[,number...]") from None
    return key, numbers


def statistics(errors):
    return [errors.mean(), *np.percentile(errors, [25, 50, 75])]


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--split", choices=SPLITS, default="val")
    parser.add_argument("--cases", help="only these case numbers, comma-separated")
    parser.add_argument("--methods", default=",".join(SETTINGS))
    parser.add_argument("--set", type=parse_setting, action="append", default=[],
                        metavar="KEY=VALUE", help="change a setting; a list for one value per level")
    parser.add_argument("--ctrl_pts", type=int, default=100,
                        help="number of control points, spread over the model (default 100)")
    parser.add_argument("--spacing", type=float, default=3,
                        help="thin both clouds to points this far apart in mm (default 3; 0: keep all)")
    parser.add_argument("--seed", type=int, default=0, help="random order of the thinning")
    parser.add_argument("--demo", default=os.path.join(HERE, "../../build/gmmreg_demo"))
    parser.add_argument("--docker", action="store_true")
    parser.add_argument("--jobs", type=int, default=1, help="cases to run at the same time")
    parser.add_argument("--threads", type=int, default=max(1, os.cpu_count() or 1),
                        help="OMP_NUM_THREADS of each run (default: all cores)")
    parser.add_argument("--data_dir", default=os.path.join(HERE, "cases"))
    parser.add_argument("--csv", help="also write one row per case and method here")
    args = parser.parse_args()
    if not os.path.isdir(args.data_dir):
        sys.exit(f"{args.data_dir} does not exist; run make_lung.py first.")
    methods = args.methods.split(",")
    for method in methods:
        if method not in SETTINGS:
            sys.exit(f"unknown method '{method}'; choose from {', '.join(SETTINGS)}")
    cases = list(SPLITS[args.split])
    if args.cases:
        wanted = [int(c) for c in args.cases.split(",")]
        if not set(wanted) <= set(cases):
            sys.exit(f"--cases must be from the {args.split} split: {cases}")
        cases = wanted

    rows = []
    print("| Method | Mean TRE (mm) | 25% | 50% | 75% | Worst case mean | Median time (s) |")
    print("| --- | --- | --- | --- | --- | --- | --- |")
    for i, method in enumerate(methods):
        settings = dict(SETTINGS[method])
        for key, numbers in args.set:
            settings[key] = (
                numbers if len(numbers) > 1 or isinstance(settings.get(key), list) else numbers[0])
        with ThreadPoolExecutor(args.jobs) as pool:
            results = list(pool.map(lambda c: register(args, method, settings, c), cases))
        if i == 0:
            before = [r[0] for r in results]
            line = [f"{v:.2f}" for v in statistics(np.concatenate(before))]
            print(f"| before | {' | '.join(line)} | {max(b.mean() for b in before):.2f} | |")
        line = [f"{v:.2f}" for v in statistics(np.concatenate([r[1] for r in results]))]
        worst = max(range(len(cases)), key=lambda k: results[k][1].mean())
        print(f"| {method} | {' | '.join(line)} | {results[worst][1].mean():.2f} "
              f"(case {cases[worst]}) | {np.median([r[2] for r in results]):.1f} |", flush=True)
        early = [c for c, r in zip(cases, results) if r[3]]
        if early:
            print(f"warning: {method} stopped before its last level in cases {early}",
                  file=sys.stderr)
        rows += [[args.split, c, method, *(f"{v:.4f}" for v in (b.mean(), *statistics(a), t)), k]
                 for c, (b, a, t, k) in zip(cases, results)]
    if args.csv:
        with open(args.csv, "w", newline="") as f:
            out = csv.writer(f)
            out.writerow("split case method before_mean mean p25 p50 p75 seconds levels_skipped".split())
            out.writerows(rows)


if __name__ == "__main__":
    main()
