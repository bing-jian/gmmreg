# NeuroPAL neuron positions

Labelled 3D neuron positions from the heads of 10 *C. elegans* worms, for testing non-rigid registration against ground truth. `C++/tests/neuropal_test.cc` uses them in two ways:

- **Within a worm (tracking):** a worm's neurons registered to a copy of themselves under a known smooth warp (`warps/`). This is like following neurons through a recording, and a working method finds almost all of them.
- **Across worms (identification):** one worm's neurons registered to another's. It's a real non-rigid 3D problem, and every neuron carries its name, so the true correspondence is known. Worms differ in ways no smooth deformation captures, so this case is much harder.

![A worm's neurons registered to a warped copy of themselves, and to another worm, before and after TPS-L2](registration.png)

The figure shows one case of each kind, before and after TPS-L2, from above and from the side. After registration, a green dot is a neuron whose nearest scene neuron is its true partner; a red cross is a miss, with a line to the true partner. Within the worm, 97.9% of neurons are found. Across worms, 50.8% are, and most misses land on a neighbouring neuron. `plot_registration.py` draws it.

## Source and license

Extracted from DANDI dandiset 000715, version 0.241009.1514: Yemini E., Hobert lab, *NeuroPAL: Atlas of C. elegans neuron locations and colors in NeuroPAL worm*, <https://doi.org/10.48324/dandi.000715/0.241009.1514>. Licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). These are the 10 reference worms of:

- Yemini E., et al. *NeuroPAL: A multicolor atlas for whole-brain neuronal identification in C. elegans.* Cell 184(1):272–288.e11 (2021). <https://doi.org/10.1016/j.cell.2020.12.012>

Changes from the source: only the neuron centroids and names were kept, converted from voxels to micrometres. The images and colour data were not used.

## Files

| File | Contents |
| --- | --- |
| `<worm>.txt` | One neuron per row: `x y z` in micrometres. x runs along the head, about 140–190 µm. |
| `<worm>_labels.txt` | The neuron's name on the same row (e.g. `AVAL`), or `-` if it was not identified. |
| `extract_neuropal.py` | Downloads the source files and writes the two files above for each worm. |
| `warps/<worm>_warp.txt` | A warped copy of `<worm>.txt`, rows shuffled (4 worms). |
| `warps/<worm>_warp_truth.txt` | For each row of `<worm>.txt`, its row in `<worm>_warp.txt`. |
| `make_warps.py` | Writes the `warps/` files (seeded; the output is committed). |
| `registration.png`, `plot_registration.py` | The figure above, and the script that runs `gmmreg_demo` and draws it. |

| Worm | Neurons | Labelled |
| --- | --- | --- |
| sub-7-YAaLR | 192 | 188 |
| sub-11-YAaLR | 194 | 193 |
| sub-20-YAaLR | 194 | 193 |
| sub-38-YAaDV | 196 | 190 |
| sub-55-YAaDV | 192 | 192 |
| sub-56-YAaDV | 196 | 191 |
| sub-62-YAaLR | 189 | 186 |
| sub-64-YAaDV | 192 | 189 |
| sub-70-YAaLR | 193 | 193 |
| sub-76-YAaDV | 193 | 188 |

No worm has a repeated name, and 168 names appear in all 10 worms.

**Orientation.** The worms fall into two groups. The five `DV` worms are within 8° of each other. The five `LR` worms are rotated 76–106° about the head axis relative to them. No worm is mirrored. The tests register within a group; a pair across groups is a large-rotation problem.

**How hard is it?** Neurons are about 3 µm from their nearest neighbour (median). Between individuals, even the best fit computed from the true labels leaves a lot of error. Over the 20 same-group pairs, the mean is 8.3 µm RMS for a rigid fit, 7.3 µm for an affine fit, and 5.9 µm for a smoothed TPS fit. So identifying neurons by position alone is limited: that TPS fit names 48% of them correctly by nearest neighbour.

## Regenerating

```bash
python3 -m venv venv && venv/bin/pip install h5py numpy
venv/bin/python extract_neuropal.py --cache /tmp/neuropal_nwb
```

This downloads about 800 MB through DANDI's public API (no account needed) and rewrites the text files here. The script checks that each neuron's mask is a single voxel and that no names repeat.

To redraw the figure (needs matplotlib, and Pillow to keep the file small):

```bash
venv/bin/pip install matplotlib pillow
venv/bin/python plot_registration.py --demo /path/to/gmmreg_demo
```

`--demo` can also be a wrapper that runs `gmmreg_demo` in the Docker image, as long as this folder is mounted at the same path inside it.

## Within-worm warps

`make_warps.py` applies three things to each of 4 worms (sub-38, sub-55, sub-7, sub-70):

- a bend of the head in the x-y plane, 10–20° over its length, as a constant-curvature arc;
- a smooth random displacement: 6 Gaussian bumps, 40 µm wide (standard deviation), each with a random displacement of 6 µm standard deviation per axis;
- 0.5 µm of jitter per coordinate, for segmentation error.

The warps move neurons 4.9–10.4 µm RMS after centring, comparable to the differences between worms. Results with the test's settings, mean over the 4 cases:

| Method | RMS (µm) | ID accuracy |
| --- | --- | --- |
| no registration (centred) | 7.08 | 32% |
| rigid | 6.82 | 61.2% |
| tps_l2 | 0.96 | 99.0% |
| tps_kc | 0.80 | 99.1% |
| grbf_l2 | 1.11 | 99.5% |
| grbf_kc | 1.07 | 99.5% |
| em_tps | 0.81 | 99.7% |
| em_grbf | 0.80 | 99.6% |

The test requires at least 97% ID accuracy from every non-rigid method.

## Across-worm baseline results

All 20 same-group pairs, using the settings of the golden cases (`C++/golden/golden_cases.cc`): σ = 0.3, 0.2, 0.1, 0.05, a TPS bending penalty of λ = 0.001 and none for GRBF, model points as control points. Measured 2026-12-20 with `bench_golden --groups neuropal-across-all`, identical at 1 and 12 threads. (The EM methods don't use the σ schedule.)

- **RMS:** distance in µm from each transformed model neuron to the scene neuron with the same name.
- **ID accuracy:** how often a model neuron's nearest scene neuron after registration has its name.

| Method | Mean RMS | Median RMS | Worst RMS | Mean ID accuracy | Lowest ID accuracy |
| --- | --- | --- | --- | --- | --- |
| no registration (centred) | 8.8 | | | 25% | |
| rigid | 8.8 | 8.6 | 12.2 | 31% | 19% |
| tps_l2 | 7.1 | 6.9 | 9.2 | 45% | 35% |
| tps_kc | 7.3 | 7.3 | 9.2 | 42% | 31% |
| grbf_l2 | 7.6 | 7.3 | 9.4 | 38% | 26% |
| grbf_kc | 7.7 | 7.6 | 9.4 | 37% | 26% |
| em_tps | 8.4 | 7.6 | 17.7 | 33% | 3% |
| em_grbf | 7.6 | 7.1 | 11.0 | 39% | 10% |

EM-TPS fails on 4 of the 20 pairs, with ID accuracy of 3–7%: sub-11→62, sub-11→70, sub-20→70 and sub-56→64. EM-GRBF fails on one (sub-11→62, 10%). The other methods don't fail on any pair. The test uses 4 pairs on which no method fails, so it stays stable; the failures are a known problem to look into.
