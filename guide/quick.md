# Quick start with Visium

## Import packages

```python
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import spatialmapkit as smk
from PIL import Image
import gzip
```

## Download the data

Breast tumor sample P26 has [Visium spot RNA counts and tissue images (GSM10145012)](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM10145012) and [Xenium single-cell RNA counts (GSM10116355)](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM10116355) in NCBI GEO.

Download the count matrices, Visium coordinates, aligned tissue image and scale factors.

```python
files = smk.datasets.visium_p26()
```

## Load and preprocess

```python
spots = smk.io.read_10x_rna(files.counts)
cells = smk.io.read_10x_rna(files.reference)
xy, scale = smk.io.read_spot_positions(files.positions, files.scale)
window = (1840, 1490, 2560, 2190)

reference, query, genes, test = smk.pp.prepare_spots(
    spots, cells, xy, bounds=window, heldout=files.heldout,
    n_reference=5000, n_genes=1200, min_reference=300, min_spot=100, seed=50,
)
reference.obs["cell_type"] = smk.pp.cluster_reference(reference, genes, n_clusters=8)
print(query.shape, reference.shape)
```

```text
(742, 37062) (5000, 5101)
```

## Explore the tissue

```python
# These bounds use pixels of the P26 registered image.
image = np.asarray(Image.open(gzip.open(files.image)).convert("RGB"))
smk.pl.tissue(image, bounds=window, context=(850, 780, 3850, 3900),
              titles=("P26 / Breast tissue", "Visium / Selected field"))
plt.show()
```

![Quick start with Visium, figure 1](_static/quick-figure-1.png)

## Run mapping

**Set the capacity of each spot**

```python
capacity = smk.pp.estimate_cells_per_spot(query, method="cytospace", features=genes)
```

**Map reference cells to spatial locations**

```python
mapping = smk.Mapping(reference, query, task="spot_capacity")
result = mapping.prepare(features=genes, capacity=capacity).solve(method="cytospace")
```

```python
print(len(result.assignments))
```

```text
3334
```

## Transfer features

```python
markers = ["VIM", "EPCAM", "KRT5"]
obs = query[:, test].to_df()
```

**Reconstruct held-out expression**

```python
prediction = result.reconstruct(features=list(test), reduce="sum")
```

```python
pred = prediction.to_df()
missing = ~prediction.obs.prediction_valid
pred.loc[missing, :] = np.nan
obs.columns = pred.columns = spots.var.loc[test, "symbol"].to_numpy()
assert obs.index.equals(pred.index) and set(markers).issubset(obs.columns)
```

## Visualize the results

```python
diameter = scale["spot_diameter_fullres"] * scale["regist_target_img_scalef"]
smk.pl.spatial_compare(obs, pred, markers, xy=xy, diameter=diameter,
                       image=image, bounds=window, cmap="YlOrRd", scale="panel")
plt.show()
```

![Quick start with Visium, figure 2](_static/quick-figure-2.png)
