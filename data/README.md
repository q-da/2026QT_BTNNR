# External datasets

Datasets are not redistributed in this package. Place the following original,
planar 8-bit YUV420 files directly in this directory (at least 20 frames):

| File | Width | Height |
|---|---:|---:|
| bus_cif.yuv | 352 | 288 |
| container_qcif.yuv | 176 | 144 |
| mobile_qcif.yuv | 176 | 144 |
| news_qcif.yuv | 176 | 144 |
| silent_qcif.yuv | 176 | 144 |
| suzie_qcif.yuv | 176 | 144 |

Common source for these standard sequences: https://media.xiph.org/video/derf/
Use the filenames, dimensions and YUV420 layout above. `qt_read_video` preserves
the supplied experiment's original YUV-to-RGB coefficients; it does not substitute
a different conversion standard. All solver inputs use RGB values in [0,1].

For COIL100, extract the original color PNG files for object 1 into
`data/coil100_object1/obj1__0.png`, `obj1__5.png`, ..., `obj1__355.png`.
The loader resizes each of the 72 views to 32 by 32 pixels.
Dataset page: https://www.cs.columbia.edu/CAVE/software/softlib/coil-100.php

The demo, synthetic truncation, local recovery and runtime experiments do not
require these datasets. Synthetic truncation additionally uses the included QTFM.
