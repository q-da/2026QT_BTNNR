# QT-BTNNR: MATLAB implementation

Code for **Quaternion Tensor Completion via a Novel Block Truncated Strategy
for Color Video Recovery**. This package contains the current joint block
algorithm, its required functions and the experiment entry points used for the
revised manuscript. See [中文说明](README_zh.md).

## Quick start

In MATLAB, change to this directory and run:

```matlab
setup_qtbtnnr;
demo_qtbtnnr;       % Small synthetic example; no dataset needed
smoke_test;         % Also compares the literal and optimized updates
```

The demo creates `results/demo/result.mat`, an editable `.fig` and a `.png`.

## Requirements

- Tested with MATLAB R2023a. The main solver uses `fft`, `ifft`, `svd`,
  `pagesvd` and `pagemtimes` on the CPU. No GPU, CUDA, MEX, .NET assembly,
  Parallel Computing Toolbox or QTFM is needed for the main solver or demo.
- Image Processing Toolbox is needed for dataset resizing, SSIM and FSIM in
  the image/video experiments.
- QTFM is included under `third_party/qtfm` for the controlled experiments,
  synthetic truncation and independent quaternion checks. Activate it with
  `setup_qtbtnnr(true)`. Add its root only; do not call `addpath(genpath(...))`.
- FSIM is included under `third_party/fsim`. Its original research/education
  permission and the included Peter Kovesi notices remain in the source.

## Solver interface and normalization

```matlab
opts = qt_options(20,1);       % mu in model units, truncation parameter r
% observed: real double [height,width,frames,4], components [scalar,i,j,k]
% mask: logical [height,width,frames], shared by all RGB components
[X,history,profile] = qt_complete_fast(observed,mask,opts);
```

RGB occupies components 2:4; the scalar component starts at zero. Set every
unobserved input component to zero. The scalar component may become nonzero in
the recovered quaternion tensor; quality scores use the RGB components.

The objective is the joint block singular value tail sum: omit the first `r`
singular values of each fixed frequency quaternion block and the first `2*r`
of each paired frequency quaternion block. It is not the sum of tails of
ordinary Fourier slices. The fast implementation uses equivalent structured
complex matrices. In this representation the cutoff is `2*r` for both types;
fixed frequency values have weight 1/2 and paired values have weight 1.

The paper uses a unitary quaternion Fourier transform along the third mode.
Raw MATLAB FFTs are used internally to construct the equivalent block spectra.
For `m` frames, `opts.mu = m * muInput`, and the raw block shrinkage threshold
is `m / opts.mu = 1 / muInput`. `qt_config.m` retains the original `muInput`
table; the experiment runners explicitly perform this conversion. The head
adjoint includes the corresponding factor `m`. Do not divide the blocks by
`sqrt(m)` without changing the complete normalization consistently.

`qt_complete_fast` is the optimized recurrence. `qt_complete` keeps the literal
four variable update order for verification. Optimization removes algebraically
redundant auxiliary arrays and batches matrix decompositions. It does not impose
an additional rank cap on singular value thresholding. `pages` is the formal
backend; the alternative `gram` and `adaptive` implementations are supplied as
optional implementations, not the default experiment backend.

## Experiment entry points

First place external files as described in [data/README.md](data/README.md).
Run `setup_qtbtnnr` after opening MATLAB, then choose an experiment:

| Command | Experiment |
|---|---|
| `run_videos(1,5)` | Bus at 50% observations; a single full resolution case |
| `run_videos` | Six videos, five observation rates, original resolutions |
| `run_sensitivity('mu')` | News, Silent and Suzie, four penalty settings |
| `run_sensitivity('rank')` | Six videos, r=1:5, at 50% observations |
| `run_objects(false)` | COIL100 with the final validation-selected parameters |
| `run_objects(true)` | Rerun COIL100 validation, then refit with all observations |
| `run_controlled(1)` | Fixed-target tests and color rotations for Silent |
| `run_controlled` | Controlled tests for all six downsampled videos |
| `run_truncation` | Strong/weak examples with shared spatial subspaces |
| `run_local_recovery` | Constructed local recovery condition and independent dense verification |
| `run_runtime` | Complete solves for spatial sizes 32,64,128,256; three masks |
| `check_dependencies` | Report MATLAB products/files needed for the main entries |

Main video runs use `L=50`, `K=100`, absolute outer tolerance `1e-3`, absolute
inner tolerance `1e-4`, `r=1`, and 20 frames. All RGB channels share the mask.
`TotalInner` is cumulative across outer iterations, so its maximum is 5000.
The video index order is Bus, Container, Mobile, News, Silent, Suzie.
Controlled test indices instead follow the original script order Silent,
News, Mobile, Container, Suzie, Bus. Their validation budgets and iteration
settings are specified in [experiments/README.md](experiments/README.md).

Main runs save MAT reconstructions and masks, CSV metrics and histories,
and figures as FIG, PNG and EPS. Complete cases are skipped on a repeated run;
an interrupted unfinished case is rerun from its beginning. Old local checkpoint
files are not required. Output folders are under `results/` and ignored by Git.

The portable runners use MATLAB `tic/toc`; runtimes depend on hardware and
thread settings. The original Windows clock/checkpoint helpers are not required.
Reference error histories are diagnostics and never determine stopping or tuning.
When supplied, computing these diagnostics is included in the runner's elapsed
time. The runtime scaling entry passes no reference tensor to the timed solver.

## Reproducibility and scope

The core kernels are copied from the final optimized implementation. Portable
entry points replace machine-specific paths and preserve the algorithm and
parameter scales. `reproducibility/source_manifest.json` records their sources
and hashes; `reproducibility/files.sha256` covers the packaged files. The small
COIL100 observation/validation masks are included to preserve its final splits.
Large videos, recovery arrays, old experiment logs and obsolete solver versions
are not included. Comparison method reconstructions and their original masks
were not supplied, so this package reruns QT-BTNNR and the specified controlled
variants; it does not claim to regenerate unavailable comparison method runs.

## Third-party notices and license status

See [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md). QTFM and FSIM retain their
own license/permission terms. No new license has been assigned to the authors'
code in this export; no blanket MIT/BSD license is implied. The authors can add
their chosen license before public release. This folder is prepared locally;
no GitHub repository has been created or uploaded automatically.
