# Bunny scans for rigid registration tests

Six range scans of the Stanford bunny on a turntable, downsampled, with each scan's true pose. These are the scans of the paper's bunny experiment (TPAMI 2011, Section 6.1.2), which registers `bun000` to `bun045` with and without added outliers. `C++/tests/bunny_test.cc` and the `bunny` group of `bench_golden` use these files.

## Source and terms

Derived from the bunny range data of the [Stanford 3D Scanning Repository](http://graphics.stanford.edu/data/3Dscanrep/), Stanford University Computer Graphics Laboratory: `bunny.tar.gz` (sha256 `a5720bd96d158df403d153381b8411a727a1d73cff2f33dc9b212d6f75455b84`), folder `bunny/data`. The dataset first appeared in:

- Turk G., Levoy M. *Zippered Polygon Meshes from Range Images.* SIGGRAPH 1994.

The repository allows use for research and free redistribution, with acknowledgement of the source. The full scans are not committed; download the archive to regenerate the files below.

## Files

| File | Contents |
| --- | --- |
| `<scan>.txt` | Scan `bun000`, `bun045`, `bun090`, `bun180`, `bun270` or `bun315`, downsampled on a 3 mm voxel grid (each occupied voxel's centroid): `x y z` in metres, in the scan's own frame. 3002–3483 points, close to the paper's 4000–5000; the bunny is about 156 × 152 × 117 mm. |
| `poses.txt` | One row per scan: its name, then the 16 entries (row by row) of the 4×4 matrix taking world coordinates into that scan's frame, the same convention as `dragon_data/poses.txt`. |
| `outliers.txt` | 3483 points (as many as `bun000.txt`) drawn uniformly, with a fixed seed, inside the bounding box of `bun000.txt`. Adding the first k rows to `bun000` gives a model that is k / (3483 + k) outliers, up to 50%. |
| `make_bunny_data.py` | Writes the files above from the extracted `bunny/data` folder (needs numpy): `python3 make_bunny_data.py <path>/bunny/data`. |

A point `p` in scan `a`'s frame is at `T_b · T_a⁻¹ · p` in scan `b`'s frame.

The names give nominal turntable angles. The true angles between neighbours are 34.3° (`bun000`–`bun045`), 55.9° (`bun045`–`bun090`), 89.9° (`bun090`–`bun180` and `bun180`–`bun270`), 44.8° (`bun270`–`bun315`) and 45.2° (`bun315`–`bun000`).

`bun.conf` gives each pose as `tx ty tz qx qy qz qw`. The scan reaches the world frame by x ↦ Rᵀx + t, where R is the usual rotation matrix of the quaternion (in effect the conjugate quaternion). With this reading, `bun000` and `bun045` meet with a median gap of 0.3 mm at full resolution. A trimmed ICP refinement moves each neighbouring pair by at most 0.35° and 0.4 mm. Reading R directly leaves the scans centimetres apart.

## How the test uses them

The settings are those of the dragon test: `normalize = 1` and four levels with σ = 0.5, 0.2, 0.1, 0.05. A case succeeds if the rotation error is below 16.22°, the paper's criterion (cos(error/2) > 0.99). The rotation is fitted from the model to the transformed model; with outliers, only `bun000`'s own points are used.

Results measured 2026-12-24, identical at 1 and 12 threads:

| Cases | Result | Test requires |
| --- | --- | --- |
| The four pairs 34–56° apart, both ways (8 cases) | 6/8 succeed, within 0.54° (mean 0.39°). `bun045` ↔ `bun090` (55.9°) fails both ways, at about 110°. | at least 5, each under 1.5° |
| The two 90° pairs, both ways (4 cases) | 0/4 (errors of 34–77°) | not tested |
| `bun000` → `bun045` with 0, 10, 20, 30, 40, 50% outliers | 0.25–0.26° and RMS 0.23–0.24 mm at every level | each under 1° |

The outlier results back the paper's statement that the method stays accurate "even when the percentage of random points is increased to 50%", which the paper gave without numbers.
