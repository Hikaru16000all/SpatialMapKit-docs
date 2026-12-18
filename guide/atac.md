# ATAC transfer in Slide-tags melanoma

## Import packages

```python
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import spatialmapkit as smk
```

## Download the data

The [eSpatial Slide-tags collection](https://github.com/xmuhuanglab/eSpatial/tree/2b481448c5ad733387baa36d0fbc5ebc3fb24a91/Data) provides paired nuclear RNA counts, ATAC peak counts and spatial coordinates from human melanoma. For the Slide-tags method, see [Russell et al., Nature (2024)](https://doi.org/10.1038/s41586-023-06837-4).

Download the paired data and the [UCSC hg38 RefSeq gene annotations](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/refGene.txt.gz).

```python
files = smk.datasets.slide_tags()
```

## Load and preprocess

```python
data = smk.io.read_slide_tags(files.rna, files.peaks, files.coords)
all_xy = pd.DataFrame(data.obsm["spatial"], index=data.obs_names)
print(data.shape, data.obsm["peaks"].shape)
```

```text
(1992, 36601) (1992, 53401)
```

```python
markers = ["AHCYL2", "POLR2F", "MAML3"]
activity = smk.pp.gene_activity_from_refseq(data, files.annotation, markers, upstream=2000)
query, reference = smk.pp.split_paired_rna(data, activity, n_genes=1200, seed=50)
assay, truth = activity.loc[reference.obs_names], activity.loc[query.obs_names]
```

```python
Q, R, xy = smk.pp.align_rna(query, reference)
print(Q.shape, R.shape)
display(Q.iloc[:3, :5])
```

```text
(664, 1200) (1328, 1200)
```

```text
MALAT1  B2M  HLA-B  CD63  NEAT1
AATCCCTGTCGCAAAC-1     540  276    105   158    165
CTATTCAGTGCTAGCG-1     128   24      8     1      7
GGGCATGAGTGAACCT-1      49   14      4     2      2
```

## Explore the tissue

```python
# Slide-tags provides nuclear coordinates. Use all nuclei to outline the sampled area.
fig, ax = plt.subplots(figsize=(6, 5))
ax.scatter(*all_xy.values.T, s=5, color="#b4bcc8", label="All nuclei")
ax.scatter(*xy.values.T, s=6, color="#007778", label="Query")
ax.set_aspect("equal")
ax.legend()
plt.show()
```

![ATAC transfer in Slide-tags melanoma, figure 1](_static/atac-figure-1.png)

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
AATCCCTGTCGCAAAC-1  TGATGAACAATTTGGT-1
CTATTCAGTGCTAGCG-1  CTGTTCATCAACAAGG-1
GGGCATGAGTGAACCT-1  CCACTTGGTGTCACGG-1
CCTGAATAGCTATTGA-1  TCCTGTTCATAATTGC-1
TGCGGTTCAGAAATGC-1  TTGTTGTTCCGCACAA-1
```

## Transfer features

**Transfer features by reference cell ID**

```python
pred = result.transfer(assay.loc[R.index], reduce="mean").to_df().loc[Q.index, markers]
```

```python
np.testing.assert_allclose(pred, assay.loc[m.reference_id, markers], atol=1e-6)
obs = truth.loc[Q.index, markers]
```

## Visualize the results

```python
# Slide-tags coordinates are not image pixels. Keep the original y direction.
smk.pl.spatial_compare(obs, pred, markers, xy=xy, invert_y=False,
                       unit="gene activity", labels=("Measured", "Transferred"))
plt.show()
```

![ATAC transfer in Slide-tags melanoma, figure 2](_static/atac-figure-2.png)
