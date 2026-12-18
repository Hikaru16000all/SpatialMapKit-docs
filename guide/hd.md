# Visium HD from bins to cells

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

NCBI GEO provides Visium HD RNA counts in 2 µm bins, tissue images and cell segmentation data for two mouse kidney samples, [47822-7 (GSM10122934)](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM10122934) and [47822-8 (GSM10122935)](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM10122935).

Use 47822-7 as the query and 47822-8 as the reference.

```python
files = smk.datasets.visium_hd_kidney()
```

## Load and preprocess

```python
published = smk.io.read_10x_counts(files.published)
bins = smk.io.read_hd_bins(
    files.counts, files.mapping, files.positions, files.scale,
    published=published, library=files.sample, tile_index=(3, 12), tile_size=230,
)
cells = smk.pp.reconstruct_cells(bins, published=published)
print(bins.shape, cells.shape)
```

```text
(32086, 19059) (1440, 19059)
```

```python
reference, query, genes, held = smk.pp.prepare_cells(
    smk.io.read_10x_counts(files.reference), cells, heldout=files.heldout,
    sample=files.sample, source=files.source, depth_range=(50, 3000),
    n_reference=12000, n_genes=1500, seed=50,
)
print(query.shape, reference.shape)
```

```text
(1213, 19059) (12000, 19059)
```

## Explore the tissue

```python
# Convert the kidney field to hires pixels.
scale = bins.uns["spatial"][files.sample]["scalefactors"]
image = np.asarray(Image.open(gzip.open(files.image)))
factor = scale["tissue_hires_scalef"]
xy = query.obsm["spatial"] * factor
bounds = (* (xy.min(0) - 12), * (xy.max(0) + 12))
smk.pl.tissue(image, bounds=bounds, titles=("Mouse kidney / Visium HD", "Selected field"))
plt.show()
```

![Visium HD from bins to cells, figure 1](_static/hd-figure-1.png)

## Run mapping

**Map reference cells to spatial locations**

```python
problem = smk.Mapping(
    reference[:, genes].copy(), query[:, genes].copy(), task="cell_unique"
)
result = problem.prepare(features="shared").solve(method="cosine")
```

```python
links = result.assignments.set_index("spatial_id").loc[query.obs_names]
assert links.reference_id.is_unique and len(links) == query.n_obs
display(links[["reference_id"]].head())
```

```text
reference_id
GSM10122934_47822-7:cellid_000207833-1  GSM10122935_47822-8:cellid_000073027-1
GSM10122934_47822-7:cellid_000206197-1  GSM10122935_47822-8:cellid_000115880-1
GSM10122934_47822-7:cellid_000207685-1  GSM10122935_47822-8:cellid_000174227-1
GSM10122934_47822-7:cellid_000206452-1  GSM10122935_47822-8:cellid_000052373-1
GSM10122934_47822-7:cellid_000207243-1  GSM10122935_47822-8:cellid_000010266-1
```

## Transfer features

```python
obs = query[:, held].to_df()
```

**Transfer features by reference cell ID**

```python
pred = result.transfer(reference[:, held].to_df()).to_df().loc[query.obs_names]
```

```python
np.testing.assert_allclose(pred, reference[links.reference_id, held].to_df())
markers = ["Kap", "Gpx3", "Umod"]
assert set(markers).issubset(obs.columns) and obs.index.equals(pred.index)
```

## Visualize the results

```python
# Match the Bin2cell suffix of each cell ID to its original bins.
ids = query.obs_names.to_series().str.split(":").str[-1]
footprints = smk.pl.bin_footprints(bins, ids, side=scale["spot_diameter_fullres"], scale=factor)
smk.pl.footprint_scores(footprints, links.score, image=image, bounds=bounds, title="Cosine similarity")
plt.show()

smk.pl.spatial_compare(obs, pred, markers, footprints=footprints,
                       image=image, bounds=bounds, cmap="autumn")
plt.show()
```

![Visium HD from bins to cells, figure 2](_static/hd-figure-2.png)

![Visium HD from bins to cells, figure 3](_static/hd-figure-3.png)
