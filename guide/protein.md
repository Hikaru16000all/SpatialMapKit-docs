# Protein transfer in renal carcinoma

## Import packages

```python
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import spatialmapkit as smk
```

## Download the data

Single-cell RNA and antibody counts, cell boundaries and DAPI images come from the [10x Genomics Xenium human renal carcinoma dataset](https://www.10xgenomics.com/datasets/xenium-protein-ffpe-human-renal-carcinoma) (CC BY 4.0).

Read selected members of the original 10x archive using HTTP range requests. Set SMK_RAW to the cache directory. The two imaging files require about 740 MB in total.

```python
files = smk.datasets.xenium_kidney()
```

```python
overview, pixel_size, (height, width) = smk.io.read_ome_overview(files.dapi, level=3)
print(overview.shape, pixel_size)
```

```text
(1708, 3375) 0.2125
```

## Load and preprocess

```python
cells = smk.io.read_xenium_assays(files.counts, files.cells)
query, reference = smk.pp.spatial_split(
    cells, n_query=600, n_reference=2000, gap=100, seed=50
)
markers = ["HLA-DR", "CD45", "CD68"]
assay, truth = reference.obsm["protein"], query.obsm["protein"]
```

```python
Q, R, xy = smk.pp.align_rna(query, reference)
print(Q.shape, R.shape)
display(Q.iloc[:3, :5])
```

```text
(600, 403) (2000, 403)
```

```text
ABCC11  ACE2  ACKR1  ACTA2  ACTG2
jffdliib-1       0     0      0      0      0
jffdmgnc-1       0     3      0      4      4
jffdfgfd-1       0     0      0      0      0
```

## Explore the tissue

```python
# The renal DAPI field is specified in micrometers.
box = np.array([5830, 2330, 6260, 2760])
px = np.rint(box / pixel_size).astype(int)
crop = smk.pl.read_crop(files.dapi, px)
extent = px[[0, 2, 3, 1]] * pixel_size
smk.pl.tissue(crop, bounds=box, extent=extent, overview=overview,
              overview_extent=(0, width * pixel_size, height * pixel_size, 0),
              titles=("Renal carcinoma / DAPI", "Query field / DAPI"))
plt.show()
```

![Protein transfer in renal carcinoma, figure 1](_static/protein-figure-1.png)

## Run mapping

```python
import anndata as ad

ref = ad.AnnData(R)
st = ad.AnnData(Q)
st.obsm["spatial"] = xy.to_numpy()
```

**Map reference cells to spatial locations**

```python
problem = smk.Mapping(ref, st, task="cell_unique")
prepared = problem.prepare(features="shared")
result = prepared.solve(method="cosine")
```

```python
m = result.assignments.set_index("spatial_id").loc[Q.index]
assert m.reference_id.is_unique and m.reference_id.isin(R.index).all()
assert len(m) == len(Q)
display(m[["reference_id"]].head())
```

```text
reference_id
jffdliib-1   lppobgkl-1
jffdmgnc-1   jjdlnkfi-1
jffdfgfd-1   ihkglidh-1
dheiaeag-1   cooiciib-1
jffdnkck-1   mglolmni-1
```

## Transfer features

**Transfer features by reference cell ID**

```python
pred = (
    result.transfer(assay.loc[R.index, markers], reduce="mean")
    .to_df()
    .loc[Q.index, markers]
)
```

```python
np.testing.assert_allclose(pred, assay.loc[m.reference_id, markers], atol=1e-6)
obs = truth.loc[Q.index, markers]
```

## Visualize the results

```python
# The boundary vertices and image extent use micrometers.
cells = smk.pl.outlines(pd.read_parquet(files.boundaries), ids=obs.index)
smk.pl.spatial_compare(obs, pred, ["CD45", "CD68", "HLA-DR"], footprints=cells,
                       image=crop, extent=extent, scale_bar=50, unit="antibody count",
                       cmap="fluorescence", percentile=100, alpha=0.72)
plt.show()
```

![Protein transfer in renal carcinoma, figure 2](_static/protein-figure-2.png)
