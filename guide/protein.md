# Protein transfer in renal carcinoma

![Measured and transferred CD45, CD68 and HLA-DR over native DAPI](_static/renal-dapi.png)

**Top row · measured antibodies. Bottom row · transferred antibodies.** Compare the curved CD45-rich rim with the central CD68-rich cluster. The three selected targets have within-field Spearman correlations of 0.73, 0.72 and 0.70, respectively. Individual cells differ even within the same cluster.

[10x Xenium human kidney cancer](https://www.10xgenomics.com/datasets/xenium-protein-ffpe-human-renal-carcinoma), CC BY 4.0. The notebook reads RNA, cell centroids, morphology and cell boundaries from the same export. Use SMK_RAW for the cache. Downloading the two image-related members requires about 740 MB. The DAPI channel is only used to display tissue.

## Locate the field on DAPI

Use the calibrated pixel size from the OME metadata. Read a downsampled overview and decode only the full-resolution tiles within the query rectangle. The original field is displayed with increasing y downward.

![Whole kidney tumor section and the original DAPI field](_static/protein_real-0.png)

## Map RNA between disjoint cells

Use the central query region and a separate reference pool. Withhold antibody measurements from the assignment solver.

Use 600 query cells and 2,000 reference cells from the same specimen. Match on 403 RNA features. Index the paired antibody table by the original reference IDs.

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

pred = result.transfer(assay.loc[R.index, markers], reduce="mean").to_df().loc[Q.index, markers]
np.testing.assert_allclose(pred, assay.loc[m.reference_id, markers], atol=1e-6)
obs = truth.loc[Q.index, markers]
print(pred.corrwith(obs, method="spearman"))
```

## Compare matched cell outlines

Both rows use the identical DAPI field. Each column shares a log-count scale. Zeros leave the DAPI visible. The selected targets illustrate within-section transfer, not independent-patient validation.

Cell polygons follow the original Xenium boundaries. Each column uses log(1 + antibody count) without spatial smoothing. [Compare RNA in the same field](xenium.md).
