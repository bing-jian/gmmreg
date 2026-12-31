[![CI](https://github.com/bing-jian/gmmreg/actions/workflows/ci.yml/badge.svg)](https://github.com/bing-jian/gmmreg/actions/workflows/ci.yml)

Robust Point Set Registration Using Gaussian Mixture Models
======

2D, Non-Rigid  | 3D, Rigid  |
--|--|
 <img src="images/fish_partial_matching.png" width="640"> |  <img src="expts/lounge_reg_sparse.png" width="640">  | 

## Description
This website hosts implementations of the robust point set registration framework described in the paper
 ["Robust Point Set Registration Using Gaussian Mixture Models"](https://github.com/bing-jian/gmmreg/blob/master/gmmreg_PAMI_preprint.pdf), Bing Jian and [Baba C. Vemuri](http://www.cise.ufl.edu/~vemuri), [IEEE Transactions on Pattern Analysis and Machine Intelligence, 2011, 33(8), pp. 1633-1645](https://ieeexplore.ieee.org/document/5674050).
An earlier conference version of this work,  "A Robust Algorithm for Point Set Registration Using Mixture of Gaussians, Bing Jian and Baba C. Vemuri.", appeared in the proceedings of ICCV'05. Here is the [bibtex entry](https://github.com/bing-jian/gmmreg/blob/master/gmmreg_bib.txt) for citing this work.

## Note
A python implementation (unoptimized and mainly for proof of concept) can be found in http://github.com/bing-jian/gmmreg-python.

## Featured Applications

 * [Neuron Tracking with Deep Learning and Targeted Augmentation](https://doi.org/10.1038/s41592-023-02096-3)

Park et al. at EPFL segment and track neurons in the moving and deforming brain of *C. elegans* with a neural network. Instead of annotating many brain postures by hand, their "targeted augmentation" synthesizes annotations for new postures by deforming a few manual ones. In ["Automated neuron tracking inside moving and deforming C. elegans using deep learning and targeted augmentation"](https://doi.org/10.1038/s41592-023-02096-3) (Nature Methods, 2024), when neurons are tracked as 3D volumes, they use our algorithm both for the coarse alignment of whole-brain images and to match the neurons of an annotated volume to those of a new posture, before optical flow refines the deformation: *"The Jian-Vemuri method ignores the identities of the neurons and matches the constellation of point clouds."* Their open-source code, [targettrack](https://github.com/rahi-lab/targettrack), calls both [gmmreg-python](https://github.com/bing-jian/gmmreg-python) and this repository's `gmmreg_demo`.

 * [Garment Retexturing](https://www.researchgate.net/publication/327835781_From_2D_to_3D_Geodesic-based_Garment_Matching)

 <img src="images/garment_retexturing.png">

Recently, a group of researchers from Estonia and Spain reported an interesting work of garment retexturing
in a paper titled ["From 2D to 3D geodesic-based garment matching"](https://link.springer.com/article/10.1007/s11042-019-7739-5). 
The GMM based point set registration algorithm was chosen by them for contour matching, a critical component in their
 method for garment retexturing. The following comments are taken from Section 3.2 in [their paper](https://arxiv.org/abs/1809.08064):

*"Out of available algorithms, we have chosen to
use non-rigid point set registration using Gaussian mixture
models (GMM) [21] because of its accurate fitting
under different conditions and fast execution time. Additionally,
Gaussian mixtures provide robust results even if
the shapes have different features, such as different neck
lines, hand positions and folds."*

 * [Tracking Neurons in a Moving and Deforming Brain](https://doi.org/10.1371/journal.pcbi.1005517)

 <img src="images/celegans_neuron_registration.png" width="720">

To record whole-brain neural activity in freely moving *C. elegans*, Nguyen et al. at Princeton had to keep track of which neuron is which while the worm's head bends and deforms. In ["Automatically tracking neurons in a moving and deforming brain"](https://doi.org/10.1371/journal.pcbi.1005517) (PLOS Computational Biology, 2017), they modified our point set registration algorithm for this. Each brain volume is represented as a Gaussian mixture, one Gaussian per neuron, with the brightness and size of the neuron setting its amplitude and width, and registered to 300 reference volumes with a thin-plate spline deformation (panel A above). The matches form a feature vector for each neuron (B), and clustering these vectors (C) gives each neuron a consistent identity over time (D). The pipeline tracked 156 neurons through an 8-minute recording.

<sub>Figure: Fig 4 of J. P. Nguyen, A. N. Linder, G. S. Plummer, J. W. Shaevitz and A. M. Leifer, "Automatically tracking neurons in a moving and deforming brain", PLOS Comput. Biol. 13(5): e1005517 (2017), [doi:10.1371/journal.pcbi.1005517](https://doi.org/10.1371/journal.pcbi.1005517). © 2017 Nguyen et al., [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); resized.</sub>

 * [Block Assembly for Global Registration of Building Scans](https://3d.bk.tudelft.nl/liangliang/publications/2016/block_assembly/block_assembly.html)
<p align="middle">
 <img src="images/portal_detection_and_matching.png" width="480">
 <img src="images/pairwise_portal_matching.png" width="480"> 
</p>

In SIGGRAPH Asia 2016,  Yan et al. proposed a method for global registration of building scans. Our GMM based point set registration algorithm was used for pairwise portal matching in their pipeline as indicated in Section 4.3 of [their paper](http://peterwonka.net/Publications/pdfs/2016.SGA.Feilong.BlockAssembly.pdf).


 * [3-D Vessel Tree Surface Reconstruction](http://www.freepatentsonline.com/10140733.pdf)

The GMM based point set registration algorithm was used in "3-D Vessel Tree Surface Reconstruction", a patent 
(United States Patent 10140733) filed by researchers at Siemens Corporate Research in Princeton, as shown in 
Eq(2) and Eq(16).

## A Unified Framework
The basic idea of the proposed point set registration framework is to *1) represent the two point sets by continuous distributions, in particular, Gaussian mixture models; 2) and then minimize the distance between the two distributions by moving one towards another.*
Interestingly, several previous well-known point set registration algorithms can all be re-formulated using this unified framework, including:

 * [[Iterative Closest Point (ICP)]](https://en.wikipedia.org/wiki/Iterative_closest_point) Besl, Paul J.; N.D. McKay (1992). 
"A Method for Registration of 3-D Shapes". IEEE Transactions on Pattern Analysis and Machine Intelligence. 14 (2): 239–256.

 * [[TPS-RPM]](https://www.cise.ufl.edu/~anand/students/chui/research.html) Haili Chui and Anand Rangarajan,
A new point matching algorithm for non-rigid registration,
Computer Vision and Image Understanding, 2003, 89(2-3), pp. 114-141.

 * [[KC-Reg]](http://www.cs.cmu.edu/~ytsin/KCReg/) Yanghai Tsin and Takeo Kanade,
A Correlation-Based Approach to Robust Point Set Registration,
ECCV (3) 2004: 558-569. 

 * [GMMREG-L2] Bing Jian and Baba C. Vemuri,
A Robust Algorithm for Point Set Registration Using Mixture of Gaussians,
ICCV 2005, pp. 1246-1251.

 * [[Coherent Point Drift (CPD)]](https://arxiv.org/pdf/0905.2635.pdf) Andriy Myronenko, Xubo B. Song, Miguel A. Carreira-Perpinan,
Non-rigid Point Set Registration: Coherent Point Drift,
NIPS 2006, pp. 1009-1016. 

Please see Fig 3. in [Jian&Vemuri PAMI'11](https://github.com/bing-jian/gmmreg/blob/master/gmmreg_PAMI_preprint.pdf) on how those methods can be reformulated under this unified framework by choosing different statistical divergence functions. 

For a growing list of recent work on point set registration/matching, please refer to [this actively maintained github repo](https://github.com/gwang-cv/Point-Set-Matching-Registration-Material).

## Quick start

The `gmmreg-builder` Docker image, which CI uses, has everything the C++ code needs. To build without Docker, see [`docs/building.md`](docs/building.md#without-docker). From the repository root, build and run the tests:

```bash
docker run --rm --user "$(id -u):$(id -g)" -v "$PWD/C++:/workspace/C++" \
  ghcr.io/bing-jian/gmmreg-builder:latest \
  bash -c "cmake -B build -S . -DCMAKE_BUILD_TYPE=Release &&
           cmake --build build --parallel \$(nproc) &&
           ctest --test-dir build --output-on-failure"
```

then register the fish example with a thin-plate spline, also in the container:

```bash
docker run --rm --user "$(id -u):$(id -g)" -v "$PWD/C++:/workspace/C++" \
  -w /workspace/C++/testdata ghcr.io/bing-jian/gmmreg-builder:latest \
  ../build/gmmreg_demo ./fish_full.toml tps_l2
```

The transformed fish is written to `C++/testdata/transformed_model.txt`. The executables in `C++/build/` need glibc 2.38 or newer (Ubuntu 24.04 or later) to run outside the container.

[`docs/building.md`](docs/building.md) covers building without Docker, the registration methods, and the configuration files.

To run registrations from a web page instead, with your own point sets or the examples, build as above, run `python3 webapp/server.py` and open http://localhost:8765; see [`webapp/README.md`](webapp/README.md).

## Reproducing the experiments

* **Stanford dragon stand** (3D rigid; Section 6.1 and Table 2 of the [PAMI'11 paper](gmmreg_PAMI_preprint.pdf)): `expts/dragon/run.sh` registers every pair of scans 24°, 48°, 72° and 96° apart. The current results and how they compare with the paper are in [`docs/implementation_notes.md`](docs/implementation_notes.md#reproducing-the-dragon-experiment).
* **Stanford lounge** (3D rigid, RGB-D frames): `expts/lounge/run.sh` registers each frame with the frame 5 later, and so do `bench_golden`'s `lounge` groups. On 2995 pairs the median rotation error is 0.41°, as in the original record, and the median time per pair 5.7 ms on 12 threads (the original record: about 60 ms, on an older CPU); see [`docs/lounge_results.md`](docs/lounge_results.md).

[`expts/README.md`](expts/README.md) explains how to get the data and run both, with Docker or locally.

## Documentation

* [`docs/algorithms.md`](docs/algorithms.md): illustrated guide to the algorithms: the L2 and KC costs, the rigid, TPS and GRBF transformations, coarse-to-fine optimization, the EM methods and the Gauss transform engines.
* [`docs/building.md`](docs/building.md): building, testing, running a registration, configuration files.
* [`expts/README.md`](expts/README.md): the dragon and lounge experiments.
* [`docs/implementation_notes.md`](docs/implementation_notes.md): reproducing the paper's dragon results, performance of the Gauss transform, fixes and open issues.
* [`docs/lounge_results.md`](docs/lounge_results.md): results on the lounge dataset, then and now.
* [`docs/performance.md`](docs/performance.md): how fast each release is on the same cases, measured together, and how to add a release.
* [`docs/paper_review.md`](docs/paper_review.md): a review of the paper's theory, presentation and experiments.
* [`docs/paper_reception.md`](docs/paper_reception.md): how the paper has been received since 2011.
