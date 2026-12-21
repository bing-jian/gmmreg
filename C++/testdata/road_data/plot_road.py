#!/usr/bin/env python3
"""Draw road.png: four road cases, before and after rigid registration.

Runs gmmreg_demo (rigid, the golden rigid settings) on road_90_clean,
road_90_outliers, road_30_missing and road_60_missing, then plots per case:

  - before: model points (blue) over scene points (grey rings);
  - after:  each model point with a partner as a green dot if it lands
            within 2% of the road's scale of that partner, or a red cross
            with a line to it if not; model points whose partner was
            removed from the scene as pale blue dots.

Usage (from this folder; needs numpy and matplotlib):
  python3 plot_road.py --demo /path/to/gmmreg_demo [--out road.png]

--demo may be a command with arguments, e.g. a `docker run ... gmmreg_demo`
wrapper; it is called as `<demo> <config.toml> rigid` from a temporary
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
CASES = ["road_90_clean", "road_90_outliers", "road_30_missing", "road_60_missing"]
CLOSE = 0.02  # x scale

# Same settings as golden/golden_cases.cc (WriteRigidConfig).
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
    subprocess.run(shlex.split(demo) + [cfg, "rigid"], cwd=work, check=True,
                   stdout=subprocess.DEVNULL)
    return np.loadtxt(out)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--demo", required=True, help="gmmreg_demo command")
    ap.add_argument("--out", default=os.path.join(HERE, "road.png"))
    args = ap.parse_args()

    model_path = os.path.join(HERE, "..", "cmu_road_data.txt")
    model = np.loadtxt(model_path)
    s = np.sqrt(((model - model.mean(0)) ** 2).sum(1).mean())
    work = tempfile.mkdtemp(prefix="plot_", dir=HERE)
    try:
        results = []
        for name in CASES:
            scene_path = os.path.join(HERE, f"{name}_scene.txt")
            t = register(args.demo, os.path.relpath(model_path, work),
                         os.path.relpath(scene_path, work), work)
            results.append((name, np.loadtxt(scene_path), t,
                            np.loadtxt(os.path.join(HERE, f"{name}_truth.txt"), dtype=int)))
    finally:
        shutil.rmtree(work)

    plt.rcParams.update({"font.size": 9, "text.color": TEXT, "axes.labelcolor": TEXT_2,
                         "xtick.color": TEXT_2, "ytick.color": TEXT_2})
    fig, axes = plt.subplots(2, 4, figsize=(11, 5.8), layout="constrained")
    for col, (name, scene, t, partner) in enumerate(results):
        has = partner >= 0
        dist = np.full(len(t), np.inf)
        dist[has] = np.sqrt(((t[has] - scene[partner[has]]) ** 2).sum(1))
        ok = has & (dist < CLOSE * s)
        bad = has & ~ok
        rms = 100 * np.sqrt((dist[has] ** 2).mean()) / s
        _, degrees, kind = name.split("_")

        before, after = axes[0, col], axes[1, col]
        for ax in (before, after):
            ax.scatter(scene[:, 0], scene[:, 1], s=22, facecolors="none", edgecolors=SCENE,
                       linewidths=0.8, label="scene")
        before.scatter(model[:, 0], model[:, 1], s=8, color=MODEL, label="model")
        before.set_title(f"{degrees}°, {kind}: {len(scene)} scene points", fontsize=10)
        for i in np.flatnonzero(bad):
            p = scene[partner[i]]
            after.plot([t[i, 0], p[0]], [t[i, 1], p[1]], color=WRONG, lw=0.8)
        after.scatter(t[~has, 0], t[~has, 1], s=8, color=UNPAIRED, label="no partner (removed)")
        after.scatter(t[ok, 0], t[ok, 1], s=8, color=CORRECT,
                      label=f"within {100 * CLOSE:.0f}% of partner")
        after.scatter(t[bad, 0], t[bad, 1], s=22, color=WRONG, marker="x", linewidths=1.2,
                      label="farther from partner")
        after.set_title(f"RMS {rms:.1f}% of scale", fontsize=10)
        for ax in (before, after):
            ax.set_aspect("equal", adjustable="datalim")
            ax.set_xticks([])
            ax.set_yticks([])
            for spine in ax.spines.values():
                spine.set_color("#d0d0d0")
    axes[0, 0].set_ylabel("before registration")
    axes[1, 0].set_ylabel("after rigid registration")
    keep = {}
    for ax in (axes[0, 0], axes[1, 2]):
        for h, lab in zip(*ax.get_legend_handles_labels()):
            keep.setdefault(lab, h)
    fig.legend(keep.values(), keep.keys(), loc="outside lower center", ncol=5, frameon=False)
    fig.suptitle("CMU road: model registered to a rotated, shifted, degraded copy", fontsize=11)
    fig.savefig(args.out, dpi=110)
    try:  # quantize to keep the PNG small; optional
        from PIL import Image
        Image.open(args.out).convert("RGB").quantize(128).save(args.out, optimize=True)
    except ImportError:
        pass
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
