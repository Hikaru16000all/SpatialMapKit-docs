# Single-cell RNA transfer in the mouse olfactory bulb

## Import packages

```python
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import spatialmapkit as smk
```

## Download the data

The [STOmics mouse olfactory bulb dataset](https://en.stomics.tech/col1331/index.html) provides Stereo-seq RNA counts, cell coordinates and segmentation boundaries in an adjusted CellBin file.

Download the adjusted CellBin file for sample `FP200009107_E414`.

```python
files = smk.datasets.stereo_bulb()
```

## Load and preprocess

```python
cells = smk.io.read_cellbin(files.gef)
q, r, genes, test = smk.pp.select_cellbin(
    cells, heldout=files.heldout, center=(5100, 7200), min_counts=420,
    n_query=2600, n_reference=12000, n_genes=1200, seed=50,
)
query, reference = cells[q], cells[r]
print(query.n_obs, reference.n_obs, len(test))
```

```text
2600 12000 48
```

## Explore the tissue

```python
# GEF borders are relative to the center of each CellBin.
xy = cells.obsm["spatial"]
footprints = smk.pl.cellbin_field(
    xy, cells.obsm["borders"], q, cells.obs["expCount"],
    ids=cells.obs_names, title="Mouse olfactory bulb",
)
plt.show()
```

![Single-cell RNA transfer in the mouse olfactory bulb, figure 1](_static/stereo-figure-1.png)

## Run mapping

**Weight candidate cells by similarity**

```python
result = (
    smk.Mapping(reference, query, task="cell_weighted")
    .prepare(features=genes)
    .solve(method="pca_knn", n_components=24, n_neighbors=40, temperature=0.07, seed=50)
)
```

```python
print(result.weights.shape)
```

```text
(2600, 12000)
```

## Transfer features

**Reconstruct held-out RNA from weighted neighbors**

```python
obs, pred = result.expression_frames(test)
```

```python
markers = ["Apoe", "Apod", "Pcp4"]
```

## Visualize the results

```python
# The query cells follow the selection order in the GEF file.
lo, hi = xy[q].min(0) - 20, xy[q].max(0) + 20
style = dict(footprints=footprints, transform="linear", cmap="teal")
smk.pl.spatial_compare(obs, pred, markers, bounds=(*lo, *hi), **style)
plt.show()
```

![Single-cell RNA transfer in the mouse olfactory bulb, figure 2](_static/stereo-figure-2.png)

```python
zoom = (* (lo + (hi - lo) * [0.24, 0.29]), * (lo + (hi - lo) * [0.62, 0.73]))
smk.pl.spatial_compare(obs, pred, markers, bounds=zoom, **style)
plt.show()
```

![Single-cell RNA transfer in the mouse olfactory bulb, figure 3](_static/stereo-figure-3.png)
