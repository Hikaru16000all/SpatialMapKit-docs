# Cortical layers in the mouse visual cortex

Use the [Allen VISp SpaceTx release](https://github.com/spacetx-spacejam/data) with the stitched DAPI maximum-intensity projection and the cell expression table from the same sample. The display transformation below is estimated from the DAPI signal and cell coordinates only.

![Visual cortex DAPI mosaic with measured and transferred Gad2 and Slc17a7](_static/merfish_real-0.png)

## Register the overview

Estimate axis scales and translations on 1,500 cells, keeping the original orientation. Test the alignment on the remaining 899 cells with ±20 pixel horizontal offsets. This checks nuclear enrichment, not subcellular precision.

Mean DAPI intensity at the validation centroids was 8,698, compared with 3,326 and 3,152 at the shifted locations. Registration is estimated. The projection alone cannot resolve individual cell boundaries.

## Map with two RNA markers withheld

The 799 queries and remaining eligible references are disjoint cells from the same image. Exclude Gad2 and Slc17a7 before assignment. The DAPI fit never enters the solver. Cells with zero training counts stay in the DAPI overview and are excluded from assignment.

Exclude 23 cells with no remaining counts. Use 799 cells as queries and 1,577 as references.

```python
st,ref = AnnData(counts.iloc[q]),AnnData(counts.iloc[r])
st.obsm["spatial"] = xy[q]
run = smk.Mapping(ref,st).prepare().solve()
assay = table[markers].set_axis(counts.index)
measured = assay.loc[st.obs_names]
predicted = run.transfer(assay.loc[ref.obs_names]).to_df()
print(predicted.corrwith(measured, method="spearman"))
```

## Compare the same cells in the original field

The first panel shows the full DAPI image. Colored rings mark cells with detected transcripts. A cell can carry both signals. Colors indicate presence only.
