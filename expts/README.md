# GMM Registration — Experiment Scripts

These scripts reproduce the 3D rigid registration experiments: the Stanford dragon stand (Section 6.1 and Table 2 of the gmmreg PAMI paper) and the Stanford lounge RGB-D sequence.

Each experiment has a pipeline in its own directory (`dragon/`, `lounge/`), driven by `run.sh`:

1. `prepare_data.py` downsamples each scan, writes it as a text point cloud, and writes its ground-truth pose (`prepared/pclouds/`, `prepared/gt_poses/`). Frames already prepared are skipped unless you pass `--overwrite`.
2. `C++/build/seq_rigid3d` registers the pairs and compares each result with the ground truth (`results/`).
3. For the dragon, `summarize.py` groups the pairs by angle and prints the success counts and rotation errors of Table 2.

`prepared/` and `results/` are not tracked by git. The older single-file scripts `dragon_expts.py` and `lounge_expts.py`, which call `gmmreg_demo` once per pair, are kept at the end of this page.

## Datasets

Both go under `data/` at the repository root.

**Dragon stand.** Download the dragon stand scans from the [Stanford 3D Scanning Repository](http://graphics.stanford.edu/data/3Dscanrep/) and extract them so that the PLY files and `dragonStandRight.conf` are in `data/dragon_stand/`:

```
data/dragon_stand/
    dragonStandRight.conf
    dragonStandRight_0.ply
    dragonStandRight_24.ply
    ...
    dragonStandRight_336.ply
```

**Lounge.** From the repository root:

```bash
wget https://github.com/isl-org/open3d_downloads/releases/download/20220301-data/LoungeRGBDImages.zip
unzip LoungeRGBDImages.zip -d data/lounge
```

which gives `data/lounge/lounge_trajectory.log` and `data/lounge/depth/000001.png` … `003000.png`.

## Running with Docker (recommended)

First build the C++ code into `C++/build/`, as described in the top-level [README](../README.md#with-docker-recommended) (`make compile` also works). Then, from the repository root:

```bash
make run-dragon
make run-lounge
```

Each runs its `run.sh` in the `gmmreg-tester` image ([`Dockerfile.tester`](../Dockerfile.tester): the builder image plus Python and the packages in `requirements.txt`), with `expts/` and `C++/build/` mounted. `make run-lounge` and `make shell` first build that image (and the builder image) locally from the Dockerfiles; `make run-dragon` uses the image as it is, which Docker pulls as `ghcr.io/bing-jian/gmmreg-tester:latest` if it is not there.

The data directory defaults to `./data`; to use another one, pass the directory that contains `dragon_stand/` or `lounge/`:

```bash
make run-dragon DATA_DIR=/path/to/data
```

`make shell` opens a shell in the tester image with the same mounts, for running the steps by hand. Files written in the container are owned by root.

## Running locally

Build the C++ code (see the top-level [README](../README.md#how-to-build-and-test-the-c-code)), then install the Python packages:

```bash
pip install -r expts/requirements.txt
```

open3d tends to lag behind new Python releases; Python 3.12, which the tester image uses, works. Then run a pipeline:

```bash
expts/dragon/run.sh
expts/lounge/run.sh
```

`run.sh` reads its paths from environment variables, with these defaults:

| Variable | Dragon default | Lounge default |
| --- | --- | --- |
| `DATA_DIR` | `data/dragon_stand` | `data/lounge` |
| `PREPARED_DIR` | `expts/dragon/prepared` | `expts/lounge/prepared` |
| `RESULTS_DIR` | `expts/dragon/results` | `expts/lounge/results` |
| `CONFIG` | `expts/dragon/dragon_stand.ini` | `expts/lounge.ini` |
| `SEQ_RIGID3D` | `C++/build/seq_rigid3d` | `C++/build/seq_rigid3d` |

## Experiment 1 — Stanford dragon stand

The 15 scans are 24° apart around the figurine. `dragon/run.sh` registers every pair 1, 2, 3 and 4 steps apart (24°, 48°, 72°, 96°), in both directions: steps 1–4 and 11–14 of a circular sequence, 30 pairs per angle. The scans are downsampled with a 0.005 voxel grid, and registration uses `dragon/dragon_stand.ini`.

Each step's results go to `results/step_N/`: one `transform_*.txt` per pair, `summary.csv` and `results.json`. `summarize.py` then prints, per angle, the number of successes (quaternion score above 0.99, as in the paper) and the rotation errors. The current results and how they compare with the paper are in [`docs/implementation_notes.md`](../docs/implementation_notes.md#reproducing-the-dragon-experiment).

`dragon/run_experiment.py` is an alternative step 2 that runs `gmmreg_demo` once per pair instead of `seq_rigid3d`; `run.sh` does not use it.

## Experiment 2 — Stanford lounge

`lounge/run.sh` converts each depth image to a point cloud (0.065 voxel grid), registers each frame with the frame 5 later, and prints `results/results.json`. Per-pair transforms and `summary.csv` are written next to it. Registration uses `expts/lounge.ini`. Results of an earlier run are shown in the top-level [README](../README.md).

## Older scripts

`dragon_expts.py` and `lounge_expts.py` predate the pipelines above. They downsample with Open3D and call `gmmreg_demo` once per pair. `dragon_expts.py` writes to `--working_dir` (by default a new directory under `/tmp`), `lounge_expts.py` to `expts/tmp/`. They need the same Python packages.

```bash
cd expts
python dragon_expts.py --data_dir ../data/dragon_stand --intervals 1,2,3
python lounge_expts.py --data_path ../data/lounge
```

`dragon_expts.py --help` lists its options (`--voxel_size`, `--working_dir`, `--visualize`, …). `lounge_expts.py` registers frames 1 and 11 with a visualization, then runs the whole sequence; edit its `__main__` block to change that. Visualization needs a display, so it does not work in the Docker container.
