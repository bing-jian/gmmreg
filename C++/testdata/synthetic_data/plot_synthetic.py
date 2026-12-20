#!/usr/bin/env python3
"""Draw synthetic.png: the four fish cases, before and after registration.

Runs gmmreg_demo (TPS-KC, the test's settings) on fish_<kind> for each
degradation, then plots per case:

  - before: model points (blue) over scene points (grey rings);
  - after:  each model point with a partner as a green dot if its nearest
            scene point is that partner, or a red cross with a line to it if
            not; model points whose partner was removed from the scene as
            pale blue dots.

Usage (from this folder; needs numpy and matplotlib):
  python3 plot_synthetic.py --demo /path/to/gmmreg_demo [--out synthetic.png]

--demo may be a command with arguments, e.g. a `docker run ... gmmreg_demo`
wrapper; it is called as `<demo> <config.toml> tps_kc` from a temporary
folder inside this one, so the paths it reads must resolve there too.
"""
import argparse
import os
import shlex
import shutil
import subprocess
import tempfile

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
KINDS = ["clean", "noise", "outliers", "missing"]
METHOD = "tps_kc"

# Same settings as golden/golden_cases.cc (WriteNonRigidConfig) for TPS-KC.
CONFIG = """[FILES]
model = "{model}"
scene = "{scene}"
transformed_model = "{out}"
[GMMREG_OPT]
normalize = 1
level = 4
sigma = [0.3, 0.2, 0.1, 0.05]
lambda = [0.001, 0.001, 0.001, 0.001]
fix_affine = [0, 0, 0, 0]
max_function_evals = [100, 200, 300, 400]
"""

MODEL = "#257de0"     # blue
SCENE = "#9c9c9c"     # neutral grey
CORRECT = "#0aac23"   # green, with a dot
WRONG = "#dc3c3d"     # red, with a cross
UNPAIRED = "#a9cdf3"  # pale blue: no partner in the scene
TEXT = "#191919"
TEXT_2 = "#666666"


def register(demo, model, scene, work):
    out = os.path.join(work, "transformed.txt")
    cfg = os.path.join(work, "cfg.toml")
    with open(cfg, "w") as f:
        f.write(CONFIG.format(model=model, scene=scene, out=out))
    subprocess.run(shlex.split(demo) + [cfg, METHOD], cwd=work, check=True,
                   stdout=subprocess.DEVNULL)
    return np.loadtxt(out)


def scale(x):
    return np.sqrt(((x - x.mean(0)) ** 2).sum(1).mean())


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--demo", required=True, help="gmmreg_demo command")
    ap.add_argument("--out", default=os.path.join(HERE, "synthetic.png"))
    args = ap.parse_args()

    model_path = os.path.join(HERE, "..", "fish_data", "fish_X.txt")
    model = np.loadtxt(model_path)
    s = scale(model)
    work = tempfile.mkdtemp(prefix="plot_", dir=HERE)
    try:
        results = []
        for kind in KINDS:
            scene_path = os.path.join(HERE, f"fish_{kind}_scene.txt")
            t = register(demo=args.demo, model=os.path.relpath(model_path, work),
                         scene=os.path.relpath(scene_path, work), work=work)
            results.append((kind, np.loadtxt(scene_path), t,
                            np.loadtxt(os.path.join(HERE, f"fish_{kind}_truth.txt"), dtype=int)))
    finally:
        shutil.rmtree(work)

    plt.rcParams.update({"font.size": 9, "text.color": TEXT, "axes.labelcolor": TEXT_2,
                         "xtick.color": TEXT_2, "ytick.color": TEXT_2})
    fig, axes = plt.subplots(2, 4, figsize=(11, 5.6), layout="constrained")
    for col, (kind, scene, t, partner) in enumerate(results):
        has = partner >= 0
        d2 = ((t[:, None, :] - scene[None, :, :]) ** 2).sum(2)
        nearest = d2.argmin(1)
        ok = has & (nearest == partner)
        bad = has & ~ok
        rms = 100 * np.sqrt(d2[has, partner[has]].mean()) / s

        before, after = axes[0, col], axes[1, col]
        for ax in (before, after):
            ax.scatter(scene[:, 0], scene[:, 1], s=26, facecolors="none", edgecolors=SCENE,
                       linewidths=1, label="scene")
        before.scatter(model[:, 0], model[:, 1], s=12, color=MODEL, label="model")
        before.set_title(f"{kind}: {len(scene)} scene points", fontsize=10)
        for i in np.flatnonzero(bad):
            p = scene[partner[i]]
            after.plot([t[i, 0], p[0]], [t[i, 1], p[1]], color=WRONG, lw=1)
        after.scatter(t[~has, 0], t[~has, 1], s=12, color=UNPAIRED, label="no partner (removed)")
        after.scatter(t[ok, 0], t[ok, 1], s=12, color=CORRECT, label="nearest is partner")
        after.scatter(t[bad, 0], t[bad, 1], s=28, color=WRONG, marker="x", linewidths=1.5,
                      label="nearest is another point")
        after.set_title(f"{ok.sum()}/{has.sum()} correct, RMS {rms:.1f}%", fontsize=10)
        for ax in (before, after):
            ax.set_aspect("equal", adjustable="datalim")
            ax.set_xticks([])
            ax.set_yticks([])
            for spine in ax.spines.values():
                spine.set_color("#d0d0d0")
    axes[0, 0].set_ylabel("before registration")
    axes[1, 0].set_ylabel(f"after {METHOD.upper().replace('_', '-')} (RMS in % of scale)")
    handles = [h for ax in (axes[0, 0], axes[1, 0]) for h in ax.get_legend_handles_labels()[0]]
    labels = [lab for ax in (axes[0, 0], axes[1, 0]) for lab in ax.get_legend_handles_labels()[1]]
    keep = {}
    for h, lab in zip(handles, labels):
        keep.setdefault(lab, h)
    fig.legend(keep.values(), keep.keys(), loc="outside lower center", ncol=5, frameon=False)
    fig.suptitle("Synthetic fish warps: model registered to a warped, degraded copy", fontsize=11)
    fig.savefig(args.out, dpi=110)
    try:  # quantize to keep the PNG small; optional
        from PIL import Image
        Image.open(args.out).convert("RGB").quantize(128).save(args.out, optimize=True)
    except ImportError:
        pass
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
