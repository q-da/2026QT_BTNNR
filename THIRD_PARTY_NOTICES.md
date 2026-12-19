# Third-party software

## QTFM: Quaternion toolbox for Matlab

Location: `third_party/qtfm/` (original toolbox distribution copied without
source changes). Authors: Stephen J. Sangwine and Nicolas Le Bihan.
Project: http://qtfm.sourceforge.net/

The toolbox's `copyright.m` states GNU GPL version 3 or later. Its `COPYING`,
`gpl.txt` and documentation license `fdl.txt` are preserved, together with the
toolbox's own per-file notices. The full distribution is retained so class
methods, private functions and license/documentation files remain together.
Only its root is added to the MATLAB path. This is an optional dependency of
the main solver; the controlled experiments and independent QTFM checks use it.

## FSIM

Location: `third_party/fsim/FeatureSIM.m`, unchanged from the supplied metric
implementation. Copyright (c) 2010 Lin Zhang, Lei Zhang, Xuanqin Mou and David
Zhang. The header grants educational/research use, copying or modification
without fee with copyright and author notices retained; commercial use requires
permission from its authors. The file also contains phase congruency and filter
code by Peter Kovesi with their own permission notices, which are retained.

Reference: L. Zhang, L. Zhang, X. Mou and D. Zhang, “FSIM: A feature similarity
index for image quality assessment”, IEEE Transactions on Image Processing,
20(8), 2378–2386, 2011. No global relicensing of these components is made here.

## MATLAB and data

MATLAB and Image Processing Toolbox are separately supplied MathWorks products;
they are not redistributed. The external datasets are not included. Follow
their providers' terms. The original author code export contains no chosen
project-wide license. Third-party licenses remain applicable to their files.
