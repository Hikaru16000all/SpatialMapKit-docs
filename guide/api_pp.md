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
