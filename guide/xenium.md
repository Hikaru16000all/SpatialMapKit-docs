# Locate a neighborhood in renal carcinoma

![Entire segmented tissue with a marked region and three region-level protein maps](_static/renal-section.png)

The gap running down the section helps locate the red box. The three lower panels show the same 600 cells in that box. Their shapes come directly from the segmentation polygons. White spaces outside the selected cells are unfilled.

[Human kidney cancer, Xenium RNA and protein](https://www.10xgenomics.com/datasets/xenium-protein-ffpe-human-renal-carcinoma) · 10x Genomics, CC BY 4.0. The figures render vendor cell polygons and assay values.

## Select the field

Download the Xenium output archive and extract `cells.csv.gz`, `cell_feature_matrix.h5` and `cell_boundaries.parquet`. Use the cell centroids in micrometers. The reference is separated from the selected field by more than 100 µm.

```python
import spatialmapkit as smk
import numpy as np
import pandas as pd

rna = smk.io.read_xenium("cell_feature_matrix.h5", "cells.csv.gz")
xy = rna.obsm["spatial"]
distance = np.linalg.norm(xy - np.median(xy, axis=0), axis=1)
ok = np.asarray(rna.X.sum(axis=1)).ravel() > 0
q = np.argsort(np.where(ok, distance, np.inf))[:600]
pool = np.flatnonzero(ok & (distance > distance[q].max() + 100))
r = np.random.default_rng(50).choice(pool, 2000, replace=False)
query, reference = rna[q].copy(), rna[r].copy()
run = smk.Mapping(reference, query).prepare(layer="counts").solve("cosine")
```

## Keep the cell shapes

```python
boundary = pd.read_parquet("cell_boundaries.parquet")
selected = boundary[boundary.cell_id.isin(query.obs_names)]
vertices = {key: g[["vertex_x", "vertex_y"]].to_numpy()
            for key, g in selected.groupby("cell_id")}
polygons = [vertices[key] for key in query.obs_names]
assert len(polygons) == 600
```

The overview uses segmented cells only. It is not a histology stain. [Fill the polygons with antibody measurements](protein.md).
