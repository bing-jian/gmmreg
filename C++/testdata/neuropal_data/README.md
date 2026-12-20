# NeuroPAL neuron positions

Labelled 3D neuron positions from the heads of 10 *C. elegans* worms, for testing non-rigid registration against ground truth. Registering one worm's neurons to another's is a real non-rigid 3D problem, and every neuron carries its name, so the true correspondence is known. `C++/tests/neuropal_test.cc` uses these files.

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

## Baseline results

All 20 same-group pairs, using the settings in `neuropal_test.cc`: σ = 0.5, 0.1, 0.02, no TPS/GRBF regularization, model points as control points. Measured 2026-12-19, identical at 1 and 12 threads.

- **RMS:** distance in µm from each transformed model neuron to the scene neuron with the same name.
- **ID accuracy:** how often a model neuron's nearest scene neuron after registration has its name.

| Method | Mean RMS | Median RMS | Worst RMS | Mean ID accuracy | Lowest ID accuracy |
| --- | --- | --- | --- | --- | --- |
| no registration (centred) | 8.8 | | | 25% | |
| rigid | 8.8 | 8.4 | 11.9 | 31% | 20% |
| tps_l2 | 7.2 | 7.1 | 8.6 | 41% | 31% |
| tps_kc | 7.4 | 7.1 | 9.4 | 40% | 29% |
| grbf_l2 | 7.7 | 7.6 | 9.1 | 36% | 22% |
| grbf_kc | 7.7 | 7.5 | 9.2 | 37% | 22% |
| em_tps | 8.4 | 7.6 | 17.7 | 33% | 3% |
| em_grbf | 7.6 | 7.1 | 11.0 | 39% | 10% |

EM-TPS fails on 4 of the 20 pairs, with ID accuracy of 3–7%: sub-11→62, sub-11→70, sub-20→70 and sub-56→64. EM-GRBF fails on one (sub-11→62, 10%). The other methods don't fail on any pair. The test uses 4 pairs on which no method fails, so it stays stable; the failures are a known problem to look into.
