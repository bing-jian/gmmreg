#!/usr/bin/env python3
"""Extract labelled neuron positions from the NeuroPAL reference worms.

Source: DANDI dandiset 000715, version 0.241009.1514 (Hobert lab,
"NeuroPAL: Atlas of C. elegans neuron locations and colors in NeuroPAL
worm"), CC BY 4.0. https://doi.org/10.48324/dandi.000715/0.241009.1514

For each of the 10 worms this writes, in the output folder:
  <worm>.txt         one neuron per row: x y z in micrometres
  <worm>_labels.txt  the neuron's name on the same row ("-" if unlabelled)

The positions are the one-voxel centroids stored in the NWB file's
NeuroPALNeurons segmentation, scaled by the volume's grid spacing.

Usage:
  python3 extract_neuropal.py [--cache DIR] [--out DIR]

Needs h5py and numpy. Downloads about 840 MB into the cache folder
(skipped for files already there with the right size) through DANDI's
public API; no account is needed.
"""
import argparse
import os
import sys
import urllib.request

import h5py
import numpy as np

DANDISET = "000715"
VERSION = "0.241009.1514"

# (worm, DANDI asset id, size in bytes) for the files of VERSION.
ASSETS = [
    ("sub-7-YAaLR", "7405726d-ac14-437d-a90c-8aa1dc0e68f5", 67636308),
    ("sub-11-YAaLR", "9b19d0d6-fea9-4590-974e-934bb9de2c10", 120864948),
    ("sub-20-YAaLR", "a0c96e54-2115-410d-8dc6-867d1945a50f", 119868148),
    ("sub-38-YAaDV", "82a652f8-faba-4bf0-9f40-4d2b66da8249", 81468020),
    ("sub-55-YAaDV", "c4488587-f762-400b-85f1-4a57ecd3ef44", 77215888),
    ("sub-56-YAaDV", "a24edb67-7c51-41f4-8e2d-b335d03fba11", 77073624),
    ("sub-62-YAaLR", "513377ea-b74b-40e9-9646-503661f8dd6b", 76009642),
    ("sub-64-YAaDV", "2201fec0-4516-485a-82b4-7781b5ebcf3a", 72843810),
    ("sub-70-YAaLR", "80ee7460-27af-432f-aba0-3c4098956efa", 71117178),
    ("sub-76-YAaDV", "b57e20ab-3ae6-4d35-b2c1-16a5a5ecd3d7", 70951868),
]

NEURONS = "processing/NeuroPAL/NeuroPALSegmentation/NeuroPALNeurons"
SPACING = "general/optophysiology/NeuroPALImVol/grid_spacing"


def download(asset_id, size, path):
    if os.path.exists(path) and os.path.getsize(path) == size:
        return
    url = f"https://api.dandiarchive.org/api/assets/{asset_id}/download/"
    print(f"downloading {os.path.basename(path)} ({size / 1e6:.0f} MB)", file=sys.stderr)
    tmp = path + ".part"
    urllib.request.urlretrieve(url, tmp)
    if os.path.getsize(tmp) != size:
        raise RuntimeError(f"{url}: expected {size} bytes, got {os.path.getsize(tmp)}")
    os.replace(tmp, path)


def read_neurons(path):
    """Returns (names, positions in micrometres) in the file's neuron order."""
    with h5py.File(path, "r") as f:
        g = f[NEURONS]
        # Each neuron's mask is a single voxel: its centroid.
        if not np.array_equal(g["voxel_mask_index"][:], np.arange(1, len(g["id"]) + 1)):
            raise RuntimeError(f"{path}: expected one voxel per neuron")
        vm = g["voxel_mask"][:]
        spacing = f[SPACING][:]
        # ID_labels is a ragged array of characters; ID_labels_index holds
        # the end offset of each neuron's name.
        chars = [c.decode() if isinstance(c, bytes) else c for c in g["ID_labels"][:]]
        ends = g["ID_labels_index"][:]
        starts = np.r_[0, ends[:-1]]
        names = ["".join(chars[s:e]).strip() for s, e in zip(starts, ends)]
    xyz = np.c_[vm["x"], vm["y"], vm["z"]].astype(np.float64) * spacing
    return names, xyz


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--cache", default="neuropal_nwb", help="folder for the downloaded NWB files")
    ap.add_argument("--out", default=os.path.dirname(os.path.abspath(__file__)),
                    help="folder for the extracted text files (default: next to this script)")
    args = ap.parse_args()
    os.makedirs(args.cache, exist_ok=True)
    os.makedirs(args.out, exist_ok=True)
    for worm, asset_id, size in ASSETS:
        nwb = os.path.join(args.cache, f"{worm}_ophys.nwb")
        download(asset_id, size, nwb)
        names, xyz = read_neurons(nwb)
        labelled = [n for n in names if n]
        if len(set(labelled)) != len(labelled):
            raise RuntimeError(f"{worm}: duplicate neuron names")
        np.savetxt(os.path.join(args.out, f"{worm}.txt"), xyz, fmt="%.4f")
        with open(os.path.join(args.out, f"{worm}_labels.txt"), "w") as f:
            f.writelines((n or "-") + "\n" for n in names)
        print(f"{worm}: {len(names)} neurons, {len(labelled)} labelled", file=sys.stderr)


if __name__ == "__main__":
    main()
