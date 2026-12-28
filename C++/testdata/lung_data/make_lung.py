#!/usr/bin/env python3
"""Download the Lung250M-4B test clouds and landmarks and write them as text.

The source is Lung250M-4B (Falta et al., NeurIPS 2023 Datasets and
Benchmarks): vessel point clouds of the same patient's lungs breathed in and
out, with landmark pairs marked by hand. See README.md for the terms.

  python3 make_lung.py    downloads cloudsTs.zip (29 MB) and
                          lms_validation.pth into download/, then writes
                          cases/ (about 8 MB). Neither is committed.

For each of the 27 cases (10 test, 17 validation), in voxels of 1 mm:

  cases/<case>_model.txt      the cloud of scan 1 (8192 points, x y z)
  cases/<case>_scene.txt      the cloud of scan 2
  cases/<case>_landmarks.txt  one pair per row: x y z in scan 1, x y z in
                              scan 2

Needs numpy and PyTorch (the files are PyTorch archives, read with
weights_only=True, which does not run code from them).
"""
import argparse
import hashlib
import io
import os
import urllib.request
import zipfile

import numpy as np
import torch

HERE = os.path.dirname(os.path.abspath(__file__))
SOURCES = {
    "cloudsTs.zip": (
        "https://cloud.imi.uni-luebeck.de/s/s64fqbPpXNexBPP/download?path=%2F&files=cloudsTs.zip",
        "b3623284f65d37781e7ab613761bf66f44c92fec2e5b1f2999532a3a69099e2d"),
    "lms_validation.pth": (
        "https://raw.githubusercontent.com/multimodallearning/Lung250M-4B/HEAD/evaluation/"
        "lms_validation.pth",
        "668d6cb7c804c6b1ca6e00f4de58a4a798792ff87a33e7827ca430c0717c2c55"),
}
NUM_POINTS = 8192


def fetch(folder, name):
    """Returns the path of a source file, downloading it if needed."""
    url, sha256 = SOURCES[name]
    path = os.path.join(folder, name)
    if not os.path.exists(path):
        print("downloading", name)
        with urllib.request.urlopen(url, timeout=60) as response:
            data = response.read()
        with open(path + ".part", "wb") as f:
            f.write(data)
        os.replace(path + ".part", path)
    with open(path, "rb") as f:
        if hashlib.sha256(f.read()).hexdigest() != sha256:
            raise SystemExit(f"{path} is not the expected file (SHA-256 differs). Delete it and "
                             "retry; if it still differs, the authors have changed it.")
    return path


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--download_dir", default=os.path.join(HERE, "download"))
    parser.add_argument("--output_dir", default=os.path.join(HERE, "cases"))
    args = parser.parse_args()
    os.makedirs(args.download_dir, exist_ok=True)
    os.makedirs(args.output_dir, exist_ok=True)
    clouds = fetch(args.download_dir, "cloudsTs.zip")
    landmarks = torch.load(fetch(args.download_dir, "lms_validation.pth"), weights_only=True)
    with zipfile.ZipFile(clouds) as z:
        for key in sorted(landmarks, key=int):
            case = f"{int(key):03d}"
            for scan, role in ((1, "model"), (2, "scene")):
                data = z.read(f"cloudsTs/coordinates/case_{case}_{scan}.pth")
                # [8192 points, centerlines, all vessel voxels]
                points = torch.load(io.BytesIO(data), weights_only=True)[0].double().numpy()
                if points.shape != (NUM_POINTS, 3):
                    raise SystemExit(f"case {case}, scan {scan}: unexpected shape {points.shape}")
                np.savetxt(os.path.join(args.output_dir, f"{case}_{role}.txt"), points, "%.10g")
            np.savetxt(os.path.join(args.output_dir, f"{case}_landmarks.txt"),
                       landmarks[key].double().numpy(), "%.10g")
    print(f"wrote {len(landmarks)} cases to {args.output_dir}")


if __name__ == "__main__":
    main()
