# Lung vessels, breathed in and out

Point clouds of the blood vessels in the same patient's lungs at two breathing states, with landmark pairs marked by hand. Registering one to the other is a real non-rigid 3D problem, with errors in millimetres that can be compared with published methods. The data are downloaded, not committed.

## Source and terms

The clouds and landmarks come from Lung250M-4B (F. Falta, C. Großbröhmer, A. Hering, A. Bigalke and M. P. Heinrich, *Lung250M-4B: A Combined 3D Dataset for CT- and Point Cloud-Based Intra-Patient Lung Registration*, NeurIPS 2023 Datasets and Benchmarks; [paper](https://papers.neurips.cc/paper_files/paper/2023/file/abf37695a4562ac4c05194d717d47eec-Paper-Datasets_and_Benchmarks.pdf), [code](https://github.com/multimodallearning/Lung250M-4B)).

- **Clouds:** published under CC BY 4.0, "for research purposes only and not for clinical usage" (the paper's supplement, Sections 3 and 7). Its exception is the CT scans of the COPDgene and EMPIRE10 cases, which are not used here.
- **Landmarks:** from the authors' repository (Apache 2.0). Those of the 10 test cases originate from [DIR-Lab COPDgene](https://med.emory.edu/departments/radiation-oncology/research-laboratories/deformable-image-registration/downloads-and-reference-data/copdgene.html) (R. Castillo et al., Phys. Med. Biol. 58:2861, 2013), which hands out its own files on request.

## Files

| File | Contents |
| --- | --- |
| `make_lung.py` | Downloads the data (29 MB, checked by SHA-256) into `download/` and writes `cases/`. Needs numpy and PyTorch. |
| `eval_lung.py` | Registers the cases with `gmmreg_demo` and scores them on the landmarks. Needs numpy and scipy. |
| `cases/<case>_model.txt`, `_scene.txt` | Scans 1 and 2: 8192 points each, `x y z` in voxels of 1 mm. Not committed. |
| `cases/<case>_landmarks.txt` | One pair per row: `x y z` in scan 1, then in scan 2. Not committed. |

There are 10 test cases (104–113, 300 pairs each) and 17 validation cases (79–100 pairs each).

## Running it

From `C++/testdata/lung_data`, after building `gmmreg_demo`:

```bash
python3 make_lung.py
python3 eval_lung.py --split val                          # for choosing settings
python3 eval_lung.py --split test                         # for reporting
python3 eval_lung.py --split val --methods tps_l2 --set sigma=0.2,0.1 --set lambda=0.01,0.001 \
    --set max_function_evals=100,200
```

Add `--docker` if `gmmreg_demo` needs a newer glibc than the system has.

The error (TRE) is the distance from each moved scan 1 landmark to its partner in scan 2, with statistics over all landmarks of the split, as in the paper. Landmarks are not cloud points, so the script rebuilds the fitted deformation to move them. For every case it checks that the rebuilt deformation moves the cloud as `gmmreg_demo` did, to within 0.001 mm.

## Results

Measured 2026-12-28 on the 10 test cases, with settings chosen on the validation cases only: 100 control points spread over the model, and the values in `eval_lung.py`.

| Method | Points | Mean TRE (mm) | 25% | 50% | 75% | Worst case (mean) | Time per case |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Before registration | | 16.25 | 10.14 | 15.94 | 21.76 | 19.80 | |
| `tps_l2` | thinned | 2.45 | 1.23 | 1.85 | 2.88 | 3.45 | 0.8 s |
| `tps_kc` | thinned | 2.51 | 1.24 | 1.90 | 2.95 | 3.65 | 0.7 s |
| `em_grbf` | thinned | 2.83 | 1.47 | 2.19 | 3.42 | 4.67 | 2.0 s |
| `grbf_kc` | thinned | 3.45 | 1.74 | 2.70 | 4.30 | 5.34 | 0.7 s |
| `grbf_l2` | thinned | 3.47 | 1.75 | 2.73 | 4.36 | 5.25 | 0.7 s |
| `em_tps` | thinned | 3.72 | 1.83 | 2.88 | 4.55 | 6.35 | 1.3 s |
| `em_grbf` | all | 2.67 | 1.38 | 2.07 | 3.21 | 4.51 | 16.7 s |
| `em_tps` | all | 3.17 | 1.58 | 2.45 | 3.86 | 5.00 | 14.1 s |
| *Published, on the same clouds:* | | | | | | | |
| CPD | all | 3.13 | 1.51 | 2.28 | 3.58 | | about 14 s |
| CPD with artery and vein labels | all | 2.59 | 1.36 | 2.01 | 3.16 | | |
| PointPWC-Net, supervised | all | 2.85 | 1.52 | 2.33 | 3.54 | | 0.2 s |
| PointPWC-Net, synthetic training | all | 2.73 | 1.52 | 2.28 | 3.45 | | 0.2 s |

- **Times** are medians of gmmreg's own setup and registration time plus the thinning, one case at a time on 6 threads of a Ryzen 5 5600X. The published CPD ran on a GPU, so the times are not like for like. With as many threads as logical cores, other running programs can slow gmmreg several times over.
- **This is the second run on the test cases.** The first, before #73 and without thinning, gave 5.86 mm for `tps_l2` and 7.03 mm for `grbf_l2`, and the EM rows for all points. The thinning was then developed on the validation cases.
- Image-based registration, which aligns the CT scans themselves instead of points taken from them, does better: the paper reports 1.45 mm for corrField and 1.53 mm for deeds on these cases. With 10 patients, differences of a tenth of a millimetre mean little.

### Why the clouds are thinned

The L2 and KC costs compare point densities, and the two scans sample the large central vessels very differently: scan 1 has dense clumps there that scan 2 lacks. On all points, `tps_l2` can lower its cost by spreading those clumps, which stretches the whole model through the affine part, which the bending energy leaves free. In one case the model grew sevenfold.

`eval_lung.py` therefore keeps only points more than 3 mm apart (`--spacing`, 0 to keep all): it visits the points in random order, keeps each one that is left and drops its neighbors. About 2400 of the 8192 points remain in each cloud. The landmarks are not used, and all of them are scored.

On the 17 validation cases (14.02 mm mean and 12.21 mm median before registration):

| Method | Points | Mean TRE (mm) | 50% | Worst case (mean) |
| --- | --- | --- | --- | --- |
| `tps_l2` | thinned | 2.66 | 2.06 | 3.77 |
| `tps_l2`, affine part fixed after the first level | all | 5.10 | 3.27 | 11.15 |
| `tps_kc` | thinned | 2.69 | 2.09 | 3.88 |
| `tps_kc` | all | 4.92 | 2.88 | 19.56 |
| `grbf_l2` | thinned | 3.27 | 2.59 | 4.74 |
| `grbf_kc` | thinned | 3.29 | 2.65 | 4.90 |
| `em_grbf` | thinned | 2.88 | 2.32 | 4.55 |
| `em_grbf` | all | 2.88 | 2.25 | 4.49 |
| `em_tps` | thinned | 3.30 | 2.68 | 5.42 |
| `em_tps` | all | 3.13 | 2.53 | 4.75 |

- Five random orders of the thinning gave means of 2.66 to 2.68 mm for `tps_l2` and 2.69 to 2.72 mm for `tps_kc`. With slightly different settings, spacings of 2, 3 and 4 mm differed by at most 0.07 mm.
- The EM settings were chosen on all points and not retuned for thinned clouds.
- **The EM methods need a small starting sigma.** On case 114, `em_grbf` went from 7.63 mm to 18.5 mm starting at sigma 0.5, and to 2.1 mm starting at 0.2.
- The paper reports 4.21 mm mean and 2.46 mm median here for CPD, and attributes the mean to one case that failed.
