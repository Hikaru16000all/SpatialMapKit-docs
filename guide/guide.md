# User guide

## Start with a spatial unit

For segmented cells, use `cell_unique` to assign one distinct reference per query. For spots containing several cells, use `spot_capacity` and provide the number of reference cells to assign at each position. A fixed capacity is an experimental assumption. Bin width alone does not establish the number of cells in a bin.

## Prepare RNA

Use two AnnData objects with observations in rows and genes in columns. Match gene identifiers across assays. Put the spatial coordinates in `obsm["spatial"]` in x, y order. Select a count layer explicitly if X has already been transformed. Keep paired measurements aligned to the original reference IDs.

```python
import spatialmapkit as smk

ds = smk.datasets.load("single_res/xenium@1")
smk.pp.check_pair(ds.reference, ds.spatial)
problem = smk.Mapping(ds.reference, ds.spatial, task=ds.task)
prepared = problem.prepare(features="shared", layer="counts")
print(prepared.summary())
run = prepared.solve(method="cosine")
print(run.assignments.head())
```

## Reuse the assignment

```python
genes = ds.spatial.var_names[:3].tolist()
prediction = run.reconstruct(features=genes)
print(prediction.obs["prediction_valid"].value_counts())
```

Use `run.transfer(assay)` for a measurement table indexed by reference cell ID. Use `run.composition(key="cell_type")` for reference annotations. Keep the validity mask when exporting results. Locations with zero capacity have no prediction.

[Map a tissue](visium.md) · [Transfer antibodies](protein.md) · [Browse API signatures](reference.md)

## From tissue to nuclei

Use the [Quick start](quick.md) for RNA-derived spot counts and [Cells per spot and within-spot localization](localization.md) for nuclear segmentation and inferred cell positions. In the latter workflow, select the image scale, estimate counts from nuclei, solve the spot assignment and call `result.refine_coordinates(segmentation)`. Retain spot resolution for comparison with measured RNA. After Bin2cell reconstruction each position represents one cell.
