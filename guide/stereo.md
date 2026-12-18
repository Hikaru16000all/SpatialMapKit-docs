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
Q, R = cells[q, genes].to_df(), cells[r, genes].to_df()
print(Q.shape, R.shape, len(test))
```

```text
(2600, 1200) (12000, 1200) 48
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

```python
from sklearn.preprocessing import normalize
from sklearn.decomposition import PCA
from threadpoolctl import threadpool_limits
from scipy.special import softmax


def transform(frame):
    z = np.log1p(1e4 * normalize(frame.to_numpy(dtype=float), norm="l1"))
    return np.clip((z - z.mean(0)) / np.maximum(z.std(0), 0.35), -4, 4)
```

**Weight candidate cells by similarity**

```python
with threadpool_limits(limits=4):
    embedding = PCA(n_components=24, random_state=50).fit_transform(
        transform(pd.concat([Q, R]))
    )
    scores, support = smk.methods.correlation_scores(
        embedding[: len(Q)], embedding[len(Q) :], metric="cosine"
    )
    scores = np.where(support, scores, -np.inf)
    idx = np.argpartition(-scores, 39, axis=1)[:, :40]
    weights = softmax(np.take_along_axis(scores, idx, axis=1) / 0.07, axis=1)
```

```python
assert np.allclose(weights.sum(1), 1)
print(weights.shape)
```

```text
(2600, 40)
```

## Transfer features

```python
assay = cells[:, test].to_df()
obs = assay.loc[Q.index]
values = assay.loc[R.index].to_numpy()[idx]
```

**Transfer expression with the same weights**

```python
pred = pd.DataFrame(
    np.einsum("ij,ijk->ik", weights, values), index=Q.index, columns=obs.columns
)
```

```python
markers = ["Apoe", "Apod", "Pcp4"]
assert set(markers).issubset(obs.columns) and obs.index.equals(pred.index)
assert set(markers).isdisjoint(genes)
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
