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

Measured 2026-12-28 on the 10 test cases, run once with the settings in `eval_lung.py`: 100 control points spread over the model, and settings chosen on the validation cases only. The `tps_l2` row used lambda 0.001 and 0.0003 with the affine part free, before #73; the script has since moved to lambda 0.001 with the affine part fixed at the second level, which has not been run on the test cases. The KC methods have not either.

| Method | Mean TRE (mm) | 25% | 50% | 75% | Worst case (mean) | Time per case |
| --- | --- | --- | --- | --- | --- | --- |
| Before registration | 16.25 | 10.14 | 15.94 | 21.76 | 19.80 | |
| `em_grbf` | 2.67 | 1.38 | 2.07 | 3.21 | 4.51 | 12.6 s |
| `em_tps` | 3.17 | 1.58 | 2.45 | 3.86 | 5.00 | 10.6 s |
| `tps_l2` | 5.86 | 1.69 | 2.90 | 5.83 | 16.06 | 2.8 s |
| `grbf_l2` | 7.03 | 2.92 | 5.23 | 9.68 | 11.25 | 3.2 s |
| *Published, on the same clouds:* | | | | | | |
| CPD | 3.13 | 1.51 | 2.28 | 3.58 | | about 14 s |
| CPD with artery and vein labels | 2.59 | 1.36 | 2.01 | 3.16 | | |
| PointPWC-Net, supervised | 2.85 | 1.52 | 2.33 | 3.54 | | 0.2 s |
| PointPWC-Net, synthetic training | 2.73 | 1.52 | 2.28 | 3.45 | | 0.2 s |

gmmreg's times are the median of its own setup and registration time, one case at a time on 12 CPU threads. The published CPD ran on a GPU, so the times are not like for like. Image-based methods, which use the CT scans, reach 1.45 mm.

- `em_grbf` is the same kind of method as CPD. Its mean is below that of the published CPD without labels and close to PointPWC-Net's, without training. With 10 patients, differences of a tenth of a millimetre mean little.
- `tps_l2` fits most cases about as well but fails on two (108 and 111, 16 mm each), which dominates its mean.

### Choosing the settings

On the validation cases (14.02 mm before registration), the chosen settings give a mean and median of 2.88 and 2.25 mm for `em_grbf` (4 settings tried), 3.13 and 2.53 mm for `em_tps` (2), 8.57 and 3.05 mm for `tps_l2` (14) and 5.38 and 3.82 mm for `grbf_l2` (11). The paper reports 4.21 and 2.46 mm there for CPD, and attributes the mean to one case that failed.

- **The EM methods need a small starting sigma.** On case 114, `em_grbf` went from 7.63 mm to 18.5 mm starting at sigma 0.5, and to 2.1 mm starting at 0.2. A likely reason is that a wide sigma first pulls all points towards the center.
- **TPS-L2 and early convergence.** The version measured here skips the finer levels when a coarse level converges before its evaluation limit, and still reports success. `eval_lung.py` warns when this happens to `tps_l2`; it cannot tell for `grbf_l2`. It did not happen to `tps_l2` with the settings above. Some settings were passed over although their validation mean was lower (from 6.53 mm): they start with lambda 0.01 at sigma 0.2, which stopped at the first level on case 8, the case examined.
