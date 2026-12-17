# Preprocessing

```{py:function} spatialmapkit.pp.check_pair(reference, spatial, spatial_key='spatial')
Inspect observation counts, overlap and coordinate availability.
```

```{py:function} spatialmapkit.pp.align_features(reference, spatial, features='shared')
Find unambiguous shared gene IDs in matching order.
```

```{py:function} spatialmapkit.pp.select_features(reference, spatial, *, exclude=(), features='shared')
Build a panel after removing reserved features.
```

```{py:function} spatialmapkit.pp.capacity(spatial, key, source='user')
Read per-spot integer capacities from spatial observations with a declared source.
```

```{py:function} spatialmapkit.pp.join_reference(reference, assay, pairs)
Link measurements using a one-to-one table of reference_id and assay_id.
```

```{py:function} spatialmapkit.pp.aggregate_bins(data, key, spatial_key='spatial')
Sum counts across registered bins and retain group centroids.
```

```{py:function} spatialmapkit.pp.gene_activity(atac, annotation, genome)
Sum raw peak counts over explicit peak_id and gene pairs. Record the genome build.
```

## Tissue images and spot capacity

`smk.pp.segment_cells(spatial, method="stardist", image_key="hires")` accepts StarDist, `cellpose_sam`, `mask` (integer labels) or `centroids` (indexed x and y). Set `scale=1` for full-resolution pixels. For a crop, `origin` gives its upper-left corner in full-resolution pixels.

`smk.pp.estimate_cells_per_spot(spatial, method="cytospace")` returns indexed integer counts. CytoSPACE defaults to five cells per spot as a mean prior. Other choices include cell2spatial, cellmap, swot, tangram, spaotsc, segmentation, fixed and custom. Supply a total or a total estimator for relative distributions. Keep validation genes out of the input with `features`.
