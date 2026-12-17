# Xenium cell-level RNA mapping

[10x Xenium human kidney cancer](https://www.10xgenomics.com/datasets/xenium-protein-ffpe-human-renal-carcinoma), CC BY 4.0. The notebook reads RNA, cell centroids, morphology and cell boundaries from the same export. Use SMK_RAW for the cache. Downloading the two image-related members requires about 740 MB. The DAPI channel is only used to display tissue.

## Locate the field on DAPI

Use the calibrated pixel size from the OME metadata. Read a downsampled overview and decode only the full-resolution tiles within the query rectangle. The original field is displayed with increasing y downward.

![Kidney tumor overview and full resolution region](_static/protein_real-0.png)

## Map RNA between disjoint cells

Use the central query region and a separate reference pool. Withhold antibody measurements from the assignment solver.

```python
import anndata as ad

ref = ad.AnnData(R)
st = ad.AnnData(Q)
st.obsm["spatial"] = xy.to_numpy()
problem = smk.Mapping(ref, st, task="cell_unique")
prepared = problem.prepare(features="shared")
result = prepared.solve(method="cosine")
m = result.assignments.set_index("spatial_id").loc[Q.index]
assert m.reference_id.is_unique and m.reference_id.isin(R.index).all()
assert len(m) == len(Q)
```

![Measured and mapped RNA within the original boundaries](_static/xenium_real-1.png)

## RNA in segmented cells

The displayed RNA features participate in mapping. These panels show fit to training features, not held-out accuracy.

For an assay held out of matching, see [protein transfer](protein.md).
