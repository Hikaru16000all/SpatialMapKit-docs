# Anatomy of a Visium section

![Mouse brain showing hippocampal anatomy and two measured transcripts](_static/brain.png)

**Follow the curve inside the box.** The dark bands in the original image help locate the hippocampal formation. In the center panel, *Hpca* is strongest along the inner curve. In the right panel, *Mbp* follows a distinct path above it. These panels show measured RNA.

## Register the measurements

[Adult Mouse Brain, Coronal](https://cf.10xgenomics.com/samples/spatial-exp/1.1.0/V1_Adult_Mouse_Brain/V1_Adult_Mouse_Brain_web_summary.html) · 10x Genomics, CC BY 4.0. Figures use the Space Ranger tissue image with registered overlays. The [GSE113576 reference](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE113576) comes from a separate mouse preoptic study.

```python
import spatialmapkit as smk
import tarfile, json
from PIL import Image
import matplotlib.pyplot as plt
import numpy as np

files = smk.datasets.fetch("real_visium/coronal@1")
tissue = smk.io.read_visium(files["coronal.h5"], files["coronal.tar.gz"])
with tarfile.open(files["coronal.tar.gz"]) as archive:
    image = Image.open(archive.extractfile("spatial/tissue_hires_image.png")).copy()
    scales = json.load(archive.extractfile("spatial/scalefactors_json.json"))

factor = scales["tissue_hires_scalef"]
xy = tissue.obsm["spatial"] * factor
radius = scales["spot_diameter_fullres"] * factor / 2
assert len(xy) == 2702
```

## Plot at the physical capture diameter

The image uses pixels with the origin in the upper left. Convert both the centers and diameters with the same scale factor. Color and opacity encode expression. Values above the 99th percentile saturate in the display only. No smoothing is applied.

```python
from matplotlib.collections import EllipseCollection

values = tissue.obs_vector("Hpca")
fraction = np.clip(values / np.percentile(values, 99), 0, 1)
fig, ax = plt.subplots(figsize=(8, 8))
ax.imshow(image)
rgba = plt.cm.inferno_r(fraction)
rgba[:, 3] = np.minimum(0.95, 1.7 * fraction)
ax.add_collection(EllipseCollection(
    2*radius, 2*radius, 0, units="xy", offsets=xy,
    transOffset=ax.transData, facecolors=rgba, linewidths=0
))
ax.set_axis_off()
plt.show()
```

[Reconstruct the section](visium.md)

## From a whole section to the query field

![Registered central field with measured training counts](_static/first_real_slice-0.png)

The cyan box encloses the 160 spots in the small tutorial case. [Compare methods](comparison.md) or [map the entire section](visium.md).

![Held-out Malat1 and mt-Co1 RNA in the central field](_static/first_real_slice-1.png)

The first two held-out genes have different count ranges in the tissue and the reference. Both rows share a log-count scale within each column.
