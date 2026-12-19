# Mapping

```{py:class} spatialmapkit.Mapping(reference: object, spatial: object, task: str = 'cell_unique')
Create a mapping problem from reference and spatial AnnData objects. Use cell_unique for one distinct reference per spatial unit, spot_capacity for multiple cells at a spot, cell_weighted for weighted reference neighbors, or native for an isolated method-specific runner.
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

```{py:method} spatialmapkit.PreparedMapping.solve(method='cosine', *, seed=42, **params)
Return a mapping result. Pass method parameters directly or bind them with `smk.methods.spec`. A weighted run retains sparse weights instead of discrete assignments.
```

```{py:method} spatialmapkit.PreparedMapping.submit(method='cosine', *, seed=42, **params)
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

## Built-in RNA mapping

```{py:method} spatialmapkit.Mapping.from_frames(reference, spatial, *, xy=None, task='cell_unique')
Create a mapping from RNA DataFrames indexed by cell ID. The optional coordinate table is reindexed to spatial IDs.
```

### Centered cosine

[Visium](visium.md) uses the selected genes to normalize each cell and spot to 10,000 counts, apply log1p and center each gene within its assay. Cosine similarities guide the capacity-constrained assignment. Candidate scores are retained for refinement. Use raw counts with the default preparation settings. With `transform=None`, provide already centered values.

```python
result = (
    smk.Mapping(reference, query, task="spot_capacity")
    .prepare(features=genes, capacity=capacity)
    .solve(method="centered_cosine")
)
obs, pred = result.expression_frames(held, reduce="sum", drop_unassigned=True)
```

### Weighted RNA neighbors

[Stereo-seq](stereo.md) uses raw training counts. The method normalizes each row to 10,000 counts and applies log1p. It scales genes jointly with a standard deviation floor of 0.35, clips values at ±4 and fits PCA. A softmax over the top cosine similarities produces the weights. Lower temperatures emphasize closer matches.

```python
result = (
    smk.Mapping(reference, query, task="cell_weighted")
    .prepare(features=genes)
    .solve(method="pca_knn", n_components=24, n_neighbors=40, temperature=0.07, seed=50)
)
obs, pred = result.expression_frames(held)
```

```{py:class} spatialmapkit.WeightedMappingRun
The CSR matrix `weights` follows query rows and reference columns. Use `reconstruct`, `transfer`, `composition`, `expression_frames` or `transfer_frame` for weighted means. Discrete assignments, nuclear refinement and assignment serialization require an assignment-based mapping.
```

## Feature tables

```{py:method} spatialmapkit.MappingRun.expression_frames(features, *, reduce='mean', symbols=None, drop_unassigned=False)
Return measured and reconstructed RNA DataFrames in the same spatial order. Supply an optional Series of unique symbols indexed by gene ID. Empty spots retain NaN predictions unless dropped. For validation, pass only features excluded from mapping.
```

```{py:method} spatialmapkit.MappingRun.transfer_frame(assay, features=None, *, reduce='mean')
Select paired assay columns and align rows to reference IDs before projection. Return a DataFrame indexed by spatial ID. Every reference must have a measured row.
```

## Spot assignments

CytoSPACE uses reference labels in `obs["cell_type"]` and estimates fractions with Seurat by default. Repeated sampling is allowed. Tangram Refinement retains probabilities before capacity-constrained assignment.

```{py:method} spatialmapkit.MappingRun.refine_coordinates(segmentation=None, method=None, **kwargs)
With discrete assignments, `result.refine_coordinates()` returns the assigned spot centers. Passing segmentation alone selects neighborhood matching for compatibility. Experimental `result.refine_coordinates(method="msr", spot_diameter=diameter)` estimates within-spot offsets from neighboring RNA and available candidate scores. Use the coordinate units of the registered tissue. Optional `constraint="soft"` or `"hard"` requires registered segmentation. Inspect `location_status`. Continuous MSR did not outperform spot centers on three simulated-spot datasets. Neither an inferred position nor a nuclear match establishes cell identity or physical contact.
```

| Method | Evidence | Required input |
| --- | --- | --- |
| `neighborhood` | Direction inferred from nearby candidate scores | Candidate scores with known semantics and nuclear centers |
| `area_rank` | Within-spot ranks of nuclear area and RNA depth | Mask areas and training RNA depth |
| `neighborhood_area` | Distance divided by spot diameter plus the rank gap | Both kinds of evidence |

The [localization tutorial](localization.md) runs all three on the same assignments. If only centroids are available, supply `object_area` indexed by nucleus ID for the rank methods. For transformed inputs, provide `reference_depth` indexed by reference ID using raw training counts. Both measurements must be finite and positive. Without overrides the rank methods count labeled pixels and sum reference counts over the mapping panel. Use `semantics` for candidate scores whose meaning is unknown.

### External candidates

Call `run.with_candidates(scores, semantics="similarity", axis="reference")` to create a separate run with labeled candidates. DataFrame rows must match reference IDs and columns must match spatial IDs. Use `axis="spatial"` for the transpose. Declare similarity, distance, probability or mass. Mark absent candidates with NaN. For repeated draws, this interface assumes a shared score per reference and spot. Preserve any native coordinates separately.

## Native assignments

Prepare `task="native"` with raw counts and coordinates in `obsm["spatial"]`. Omit capacity. Use `cell_type="cell_type"` to select a reference annotation column. The method receives only the training panel and the specified annotations. A `NativeMappingRun` exposes `assignments`, `reconstruct`, `transfer`, `composition` and `expression_frames`. Its binary pairs carry no probabilities. Inspect `result.provenance["primary_export"]` and `result.provenance["strategy"]` for the output and discretization rule. A cell can occur at multiple spots. An empty spot has `prediction_valid=False`. For within-spot refinement with binary pairs, use `area_rank`. Neighborhood methods require additional candidate scores.

## Continuous positions

Call `result.refine_coordinates(method="cellrefiner", seed=50)` without segmentation on a discrete assignment result. Choose `cmap`, `cellrefiner`, `swot`, `spatrio`, `density`, `celery`, `celltrek`, `scspace` or `stem`. See [Continuous cell coordinates](coordinates.md) for all nine calls.

The result retains one row per assignment. `spatial_id` stays fixed even when the inferred point lies outside the spot. `distance_to_spot` is the displacement from its center in input units. Pass `radius=` in those units to add `inside_spot`. Missing positions are marked `unlocated`. No predictions are clipped or snapped to nuclei. Use `weights=` with a reference-by-spot DataFrame for STEM if the map has no retained probabilities or transport mass. A row with no mass has no inferred coordinate.
