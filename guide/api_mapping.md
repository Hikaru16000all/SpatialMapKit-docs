# Mapping

```{py:class} spatialmapkit.Mapping(reference: object, spatial: object, task: str = 'cell_unique')
Create a mapping problem from reference and spatial AnnData objects. Use cell_unique for one reference per spatial unit or spot_capacity for multiple sources.
```

```{py:method} spatialmapkit.Mapping.prepare(*, features='shared', layer=None, capacity=None, capacity_source='user', spatial_key='spatial', transform='log1p')
Align the training panel and select a count layer. For spot_capacity pass an integer vector aligned to spatial rows. Set transform=None for preprocessed matrices.
```

```{py:method} spatialmapkit.PreparedMapping.summary()
Report dimensions, capacity and transformations without running a solver.
```

```{py:method} spatialmapkit.PreparedMapping.inspect(method='cosine')
Check method eligibility and the size of the dense candidate matrix.
```

```{py:method} spatialmapkit.PreparedMapping.solve(method='cosine', *, seed=42)
Return decoded assignments, native scores when available and provenance. Built-in interactive comparators accept cosine or pearson.
```

```{py:method} spatialmapkit.PreparedMapping.submit(method='cosine', *, seed=42)
Start an in-process job. Use status(), result() or cancel() on the handle.
```

```{py:method} spatialmapkit.MappingRun.reconstruct(features=None, reduce='mean')
Aggregate selected reference RNA features at each location. Choose mean or sum.
```

```{py:method} spatialmapkit.MappingRun.transfer(assay, reduce='mean')
Transfer reference-indexed numeric measurements or a categorical Series. Every reference ID needs a matched row.
```

```{py:method} spatialmapkit.MappingRun.composition(key='cell_type', normalize=True)
Estimate proportions from the named reference observation column. Set normalize=False for counts.
```

```{py:method} spatialmapkit.MappingRun.write(path)
Save inputs, assignments, provenance and any native scores to a new directory. Keep sensitive inputs local.
```

```{py:function} spatialmapkit.io.read_result(path)
Read a saved run from its directory for further analysis.
```

## Spot assignments

For `task="spot_capacity"`, supply an indexed capacity vector and reference labels in `obs["cell_type"]`. CytoSPACE estimates fractions with Seurat by default and may sample the same reference more than once. Tangram Refinement preserves cell-to-spot probabilities before constrained assignment.

`result.refine_coordinates(segmentation)` returns experimental inferred coordinates. The default `neighborhood` method requires local candidate scores. Check `location_status` and `attrs["unmatched_nuclei"]`. A matched nucleus does not establish cell identity.

For `method="neighborhood_area"`, also pass `object_area` indexed by segmentation ID and `reference_depth` indexed by reference ID. Use positive finite Series with raw training RNA totals and exclude validation genes. The cost combines distance divided by spot diameter with the absolute gap in within-spot percentile ranks. `method="area_rank"` uses the rank gap alone and does not require candidate scores. Area and RNA depth may be weakly associated across specimens.

### External candidates

Call `run.with_candidates(scores, semantics="similarity", axis="reference")` to create a separate run with labeled candidates. DataFrame rows must match reference IDs and columns must match spatial IDs. Use `axis="spatial"` for the transpose. Declare similarity, distance, probability or mass. Mark absent candidates with NaN. For repeated draws, this interface assumes a shared score per reference and spot. Preserve any native coordinates separately.
