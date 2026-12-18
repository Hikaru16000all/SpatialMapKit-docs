# CosMx in lung carcinoma

## Import packages

```python
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import spatialmapkit as smk
```

## Download the data

The [NanoString CosMx lung cancer dataset documented by Squidpy](https://squidpy.scverse.org/en/stable/notebooks/tutorials/tutorial_nanostring.html) provides single-cell RNA counts, fluorescence images and segmentation masks for FFPE non-small cell lung cancer tissue (Lung5, replicate 2). For the imaging method, see [He et al., Nature Biotechnology (2022)](https://doi.org/10.1038/s41587-022-01483-z).

Download the first 25 MB of the count table for the first two fields and check cell IDs against the full metadata.

```python
files = smk.datasets.cosmx_lung()
```

## Load and preprocess

```python
df, metadata, image, mask = smk.io.read_cosmx_fields(
    files.counts, files.metadata, files.image, files.mask, fovs=(1, 2), partial=True
)
```

```python
markers = ["EPCAM", "CD74"]
st, ref, q, r, qids = smk.pp.prepare_cosmx(
    df, metadata, query_fov=1, reference_fov=2, heldout=markers
)
print(st.shape, ref.shape)
```

```text
(2302, 958) (3664, 958)
```

## Explore the tissue

```python
smk.pl.tissue(image, titles=["Lung5 / FOV 1"])
plt.show()
```

![CosMx in lung carcinoma, figure 1](_static/cosmx-figure-1.png)

## Run mapping

**Map reference cells to spatial locations**

```python
result = smk.Mapping(ref, st).prepare().solve(method="cosine")
```

## Transfer features

**Transfer features by reference cell ID**

```python
pred = result.transfer_frame(r, features=markers)
```

```python
print(st.shape, ref.shape)
```

```text
(2302, 958) (3664, 958)
```

## Visualize the results

```python
# qids links each FOV 1 cell to its original mask label.
smk.pl.spatial_compare(q, pred, markers, image=image, mask=mask, mask_ids=qids,
                       cmap="autumn", percentile=100, labels=("Measured", "Transferred"))
plt.show()
```

![CosMx in lung carcinoma, figure 2](_static/cosmx-figure-2.png)
