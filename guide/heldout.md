# Hold out a gene panel

![Three gene pairs on the same mouse brain section](_static/brain-compare.png)

**Top row, measured. Bottom row, reconstructed.** The broad *Snap25* pattern is easier to recover than the thin hippocampal bands of *Hpca*. At the upper edge of the hippocampus, *Mbp* retains part of the curved signal, with more isolated high values in the prediction.

The image displays selected genes. Each panel divides counts by its own 99th percentile to compare relative distributions across assays. The same color scale runs from zero to one. Coordinates and capture diameters are shared. No interpolation or smoothing was used.

## Evaluate all twelve genes

Continue from [the section mapping](visium.md). Sum the reference counts assigned to each spot and align the observed rows by barcode. Compute correlations on original counts.

```python
prediction = ref[held].sparse.to_dense().loc[links.reference_id]
prediction = prediction.groupby(links.spatial_id.to_numpy()).sum()
observed = st[:, held].to_df().loc[prediction.index]
print(prediction.corrwith(observed, method="spearman"))
```

| Gene | Spearman correlation | Gene | Spearman correlation |
|---|---:|---|---:|
| Hpca | 0.490 | Prox1 | 0.138 |
| Mbp | 0.540 | Plp1 | 0.588 |
| Snap25 | 0.753 | Rbfox3 | 0.500 |
| Gad1 | 0.369 | Slc17a7 | −0.003 |
| Pcp4 | 0.291 | Cux2 | 0.045 |
| Camk2a | 0.329 | Ttr | −0.004 |

The same reference does not recover every pattern. The nearly zero correlations for *Ttr* and *Slc17a7* are included in the table.

[Adult Mouse Brain, Coronal](https://cf.10xgenomics.com/samples/spatial-exp/1.1.0/V1_Adult_Mouse_Brain/V1_Adult_Mouse_Brain_web_summary.html) · 10x Genomics, CC BY 4.0. Figures use the Space Ranger tissue image with registered overlays. The [GSE113576 reference](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE113576) comes from a separate mouse preoptic study.
