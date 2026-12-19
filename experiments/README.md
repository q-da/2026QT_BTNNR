# Experiment settings

All entry points use paths relative to `setup_qtbtnnr.m`. Outputs are written
to `results/`. No data outside this package is searched automatically.

## Videos and parameter scans

20 frames at native resolution; RGB-shared masks. Per-video Twister seed 0
generates masks successively for rates 0.1,0.2,0.3,0.4,0.5, as in the formal
reruns. Outer limit L=50, inner limit K=100, absolute tolerances 1e-3 and 1e-4.
Main r=1. Model mu is 20 times the table in `src/qt_config.m`.
Bus uses 8 CPU threads; other videos use 4. The previous thread setting is restored.
The penalty scan uses muInput={0.5,1,1.5,2} for News/Suzie and {1,1.5,2,2.5}
for Silent. Rank sensitivity uses r=1:5 at the main 50% mask and mu.

## COIL100

Object 1, 72 views, resized to 32 by 32; rates 0.5,0.4,0.3. The saved
observation and validation masks contain no image data. Ten percent of the
observations are held out; training and validation masks are disjoint and
their union is the observed mask. Candidate (r,muModel) pairs are
(4,7.2),(5,10.8),(6,12.6). Select by RGB validation MSE and refit using all
observations. Final choices: (6,12.6) at 50%/40%; (4,7.2) at 30%.
L=50, K=100 and the main tolerances; 4 CPU threads.

## Fixed-target and color-coordinate tests

`run_controlled` uses the supplied QTFM-based implementation, independently
checked against the optimized joint block operators. Each of six videos is
resized to 24 by 32, using its first 20 frames. Target is original frame 10;
contexts are {10}, {8,...,12}, {5,...,14}, {1,...,20}. Every input frame is
incomplete. Two RGB-shared masks each observe exactly 50% of each frame.
The target observation and validation pixels stay fixed across conditions.

Ten percent of observed pixels are reserved for validation. Select eta in
{0.125,0.5,2,8} and K in {20,60,100}; one outer linearization is used in these
matched tests. Raw spectral threshold is eta*sqrt(number of input frames).
Other conditions independently permute other frames together with their masks,
or repeat the target mask in all frames. The full context also compares ordinary
slice and independent RGB variants and a temporal mean. Color tests hold the
selected parameters fixed, rotate RGB vectors, invert the rotations, and evaluate
unclipped colors. `Rotation` in the CSV uses the original script order; the paper
displays the same three matrices with the last two reordered. Seeds are in the
scripts; they are not tuned by recovery scores.

## Synthetic truncation

Eight 24 by 32 RGB frames share two orthonormal spatial bases. Strong and weak
instances scale the same random coefficients by 0.4 and 0.04 around 0.5.
Compare r=2 with r=0, rates 20%/40%/60%, two masks, ten percent observation
holdout. Select eta from the same four values and 60 or 180 cumulative updates
(one or three outer linearizations, each with K=60). No external saved tensor
from the exploratory experiments is required.

## Constructed recovery condition

`run_local_recovery` constructs a 4 by 5 by 4 tensor with exact single/paired
block ranks 1/2. Three masks have the same 50% coverage but distributed missing
pixels, a missing row, or a missing frame. It computes the complete real
observation/normal-space operator, smallest singular values and nullities,
and checks the normal operator independently using a full block-circulant
construction. It saves recovery histories, alternative completions in ambiguous
cases, CSVs and FIG/PNG/EPS/PDF figures. No QTFM or external data is needed.

## Runtime

`run_runtime` performs complete solves at n=32,64,128,256 with 20 frames,
three 50% masks, r=1, muModel=20, L=50, K=100, and 4 CPU threads.
Outer spectra, inner shrinkage and remaining solver operations are timed with
tic/toc. Remaining operations include projection, array updates, stopping checks,
and bookkeeping. The entry creates the four-format runtime/scalability figure.
Timings are local measurements, not copied values from the paper.
