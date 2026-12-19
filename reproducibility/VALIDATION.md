# Package validation

Validated on 2026-12-17 with MATLAB R2023a (9.14) and Image Processing
Toolbox 11.7. Checks started from MATLAB's default path and used only this
package for project functions.

- All six optimized core kernel files are byte-for-byte identical to their
  source versions recorded in `source_manifest.json`.
- Literal four variable updates and optimized updates agree for 1, 5 and 6
  frames. Relative differences are 1.83e-15, 2.16e-15 and 1.84e-15.
- Zero-threshold reconstruction errors are below 2.30e-15. Observed entries
  remain exactly equal to their input values.
- Independent QTFM head, shrinkage and objective checks passed. Fifteen
  controlled operator cases and two four variable recurrence checks passed.
- The joint block objectives, head directions and shrinkage steps passed
  the color rotation checks, for both r=0 and r=1 where applicable.
- The standalone synthetic demo ran and exported its FIG and PNG files.
- The constructed local recovery experiment reproduced block ranks [1,2,1],
  operator nullities [0,16,32], and relative recovery errors approximately
  [0.03188675,0.59036874,0.22111521]. Its independent full block-circulant
  verification gave a relative normal-operator Gram difference of 1.94e-15.
  The experiment exported MAT, CSV, FIG, PNG, EPS and PDF files.
- MATLAB dependency analysis reported MATLAB and Image Processing Toolbox
  for the main experiment entries. Runtime SSIM and FSIM identity checks passed.
- MATLAB Code Analyzer found no parser errors in 46 project MATLAB files.

Packaging changes are limited to portable paths, experiment entry points,
documentation, plot presentation and a singleton-dimension fix in the QTFM
verification helper `r2_block_ops.m`. The main numerical kernels are unchanged.
The portable runtime runner replaces the machine-specific Windows timing helper
with MATLAB tic/toc; elapsed times are measured on the computer performing a run.

These are package and small numerical consistency checks. The full video,
parameter scan and COIL100 experiments were not rerun as part of packaging.
