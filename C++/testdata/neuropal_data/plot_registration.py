#!/usr/bin/env python3
"""Draw registration.png: what the NeuroPAL test cases look like.

Runs gmmreg_demo (TPS-L2, the test's settings) on one across-worm pair and
one within-worm warp, then plots each before and after registration, seen
from above (x-y) and from the side (x-z):

  - before: model neurons (blue) over scene neurons (grey rings), centred;
  - after:  each model neuron as a green dot if its nearest scene neuron is
            its true partner, or a red cross with a line to the true partner
            if not.

Usage (from this folder; needs numpy and matplotlib):
  python3 plot_registration.py --demo /path/to/gmmreg_demo [--out registration.png]

--demo may be a command with arguments, e.g. a `docker run ... gmmreg_demo`
wrapper; it is called as `<demo> <config.toml> tps_l2` from a temporary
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
ACROSS = ("sub-38-YAaDV", "sub-64-YAaDV")
WITHIN = "sub-55-YAaDV"

# Same settings as golden/golden_cases.cc (WriteNonRigidConfig) for TPS-L2.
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
TEXT = "#191919"
TEXT_2 = "#666666"


def register(demo, model, scene, work):
    out = os.path.join(work, "transformed.txt")
    cfg = os.path.join(work, "cfg.toml")
    with open(cfg, "w") as f:
        f.write(CONFIG.format(model=model, scene=scene, out=out))
    subprocess.run(shlex.split(demo) + [cfg, "tps_l2"], cwd=work, check=True,
                   stdout=subprocess.DEVNULL)
    return np.loadtxt(out)


def load_labels(worm):
    with open(os.path.join(HERE, f"{worm}_labels.txt")) as f:
        return [line.strip() for line in f]


def partners_by_name(model_labels, scene_labels):
    index = {n: j for j, n in enumerate(scene_labels) if n != "-"}
    return np.array([index.get(n, -1) for n in model_labels])


def score(t, scene, partner):
    has = partner >= 0
    d2 = ((t[has, None, :] - scene[None, :, :]) ** 2).sum(-1)
    correct = np.zeros(len(t), bool)
    correct[has] = d2.argmin(1) == partner[has]
    rms = np.sqrt(((t[has] - scene[partner[has]]) ** 2).sum(1).mean())
    return correct, has, rms


def draw_before(axes, model, scene):
    model = model - model.mean(0) + scene.mean(0)
    for ax, (i, j) in zip(axes, [(0, 1), (0, 2)]):
        ax.scatter(scene[:, i], scene[:, j], s=34, facecolors="none", edgecolors=SCENE,
                   linewidths=1.0, label="scene neurons", zorder=1)
        ax.scatter(model[:, i], model[:, j], s=12, color=MODEL, edgecolors="white",
                   linewidths=0.6, label="model neurons", zorder=2)


def draw_after(axes, t, scene, partner):
    correct, has, rms = score(t, scene, partner)
    wrong = has & ~correct
    for ax, (i, j) in zip(axes, [(0, 1), (0, 2)]):
        ax.scatter(scene[:, i], scene[:, j], s=34, facecolors="none", edgecolors=SCENE,
                   linewidths=1.0, zorder=1)
        for k in np.flatnonzero(wrong):
            p = scene[partner[k]]
            ax.plot([t[k, i], p[i]], [t[k, j], p[j]], color=WRONG, linewidth=0.7,
                    alpha=0.6, zorder=2)
        ax.scatter(t[correct, i], t[correct, j], s=12, color=CORRECT, edgecolors="white",
                   linewidths=0.6, zorder=3, label="nearest neuron is the true partner")
        ax.scatter(t[wrong, i], t[wrong, j], s=22, color=WRONG, marker="x", linewidths=1.2,
                   zorder=3, label="missed (line to true partner)")
    return correct[has].mean(), rms


def style(ax, ylabel, xlabel):
    ax.set_aspect("equal", adjustable="box")
    ax.tick_params(colors=TEXT_2, labelsize=8, length=3)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#cccccc")
    ax.set_ylabel(ylabel, color=TEXT_2, fontsize=8)
    ax.set_xlabel(xlabel, color=TEXT_2, fontsize=8)


def save_small_png(fig, path):
    """Saves with a reduced palette (the figure uses a handful of colours)."""
    fig.savefig(path, dpi=100, facecolor="white")
    try:
        from PIL import Image
    except ImportError:
        return
    Image.open(path).convert("RGB").quantize(colors=64).save(path, optimize=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--demo", required=True, help="gmmreg_demo, or a command that runs it")
    ap.add_argument("--out", default=os.path.join(HERE, "registration.png"))
    args = ap.parse_args()

    work = tempfile.mkdtemp(prefix="plot_", dir=HERE)
    try:
        a_model = np.loadtxt(os.path.join(HERE, f"{ACROSS[0]}.txt"))
        a_scene = np.loadtxt(os.path.join(HERE, f"{ACROSS[1]}.txt"))
        a_partner = partners_by_name(load_labels(ACROSS[0]), load_labels(ACROSS[1]))
        a_result = register(args.demo, os.path.join(HERE, f"{ACROSS[0]}.txt"),
                            os.path.join(HERE, f"{ACROSS[1]}.txt"), work)

        w_model = np.loadtxt(os.path.join(HERE, f"{WITHIN}.txt"))
        w_scene_file = os.path.join(HERE, "warps", f"{WITHIN}_warp.txt")
        w_scene = np.loadtxt(w_scene_file)
        w_partner = np.loadtxt(os.path.join(HERE, "warps", f"{WITHIN}_warp_truth.txt"), dtype=int)
        w_result = register(args.demo, os.path.join(HERE, f"{WITHIN}.txt"), w_scene_file, work)
    finally:
        shutil.rmtree(work, ignore_errors=True)

    fig = plt.figure(figsize=(12, 7.4), facecolor="white")
    rows = fig.subfigures(5, 1, height_ratios=[0.5, 1, 1, 1, 1])
    axes = [row.subplots(1, 2, sharex=True) for row in rows[1:]]
    draw_before(axes[0], w_model, w_scene)
    acc_w, rms_w = draw_after(axes[1], w_result, w_scene, w_partner)
    draw_before(axes[2], a_model, a_scene)
    acc_a, rms_a = draw_after(axes[3], a_result, a_scene, a_partner)

    titles = [
        f"Within a worm, before: {WITHIN} and a smoothly warped copy of it (centred)",
        f"Within a worm, after TPS-L2: {100 * acc_w:.1f}% of neurons found, RMS {rms_w:.1f} µm",
        f"Across worms, before: {ACROSS[0]} onto {ACROSS[1]} (centred)",
        f"Across worms, after TPS-L2: {100 * acc_a:.1f}% of neurons found, RMS {rms_a:.1f} µm",
    ]
    for r, row in enumerate(rows[1:]):
        row.suptitle(titles[r], x=0.01, ha="left", color=TEXT, fontsize=10)
        style(axes[r][0], "y (µm)", "x along the head (µm)" if r == 3 else "")
        style(axes[r][1], "z (µm)", "x along the head (µm)" if r == 3 else "")

    head = rows[0]
    head.text(0.01, 0.80, "NeuroPAL neurons registered with gmmreg (TPS-L2)", color=TEXT,
              fontsize=12, weight="bold", ha="left")
    head.text(0.27, 0.02, "Top view (x–y)", color=TEXT_2, fontsize=9, ha="center")
    head.text(0.76, 0.02, "Side view (x–z)", color=TEXT_2, fontsize=9, ha="center")
    handles = (axes[0][0].get_legend_handles_labels()[0] +
               axes[1][0].get_legend_handles_labels()[0])
    labels = (axes[0][0].get_legend_handles_labels()[1] +
              axes[1][0].get_legend_handles_labels()[1])
    head.legend(handles, labels, loc="center left", ncol=4, fontsize=8, frameon=False,
                bbox_to_anchor=(0.0, 0.45))
    save_small_png(fig, args.out)
    print(f"wrote {args.out}: within {100 * acc_w:.1f}% {rms_w:.2f} um, "
          f"across {100 * acc_a:.1f}% {rms_a:.2f} um")


if __name__ == "__main__":
    main()
