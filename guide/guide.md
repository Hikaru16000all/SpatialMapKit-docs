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

## Compare measured and transferred features

Pass two DataFrames indexed by spatial ID. The rows may be in different orders. Match the geometry to the measured IDs before plotting.

```python
smk.pl.spatial_compare(
    measured, predicted, ["CD45", "CD68"],
    footprints=smk.pl.outlines(boundaries, ids=measured.index),
    image=dapi, extent=extent, scale_bar=50, unit="antibody count",
)
```

Each column uses one scale for the measured and predicted panels by default. Use `scale="panel"` for relative patterns with independently scaled intensities. Both modes plot the original observations without smoothing.

## Choose a mapping and transfer features

Use `cell_unique` to assign distinct reference cells, `spot_capacity` to fill a known number of places per spot, or `cell_weighted` to combine several RNA neighbors for each query cell. Use `result.expression_frames(features)` for aligned measured and reconstructed RNA, and `result.transfer_frame(assay)` for a paired reference table.

| Spatial unit | Mapping | Output |
| --- | --- | --- |
| One cell | `cell_unique` with `cosine` | One distinct reference per query |
| Multiple cells per spot | `spot_capacity` with `centered_cosine` | Assignments and candidate similarities for within-spot refinement |
| One cell with multiple plausible sources | `cell_weighted` with `pca_knn` | Sparse weights, with one row per query and one column per reference |

In the weighted workflow, the same reference may contribute to several queries. Each row sums to one. Inspect `result.weights` alongside `result.spatial.obs_names` and `result.reference.obs_names`. Keep validation genes outside the training panel in all three workflows.

## Use raw files

Call a named dataset function once to download its files. Set `cache_dir` or the `SMK_RAW` environment variable to reuse downloads. With local files, pass paths directly to the readers.

```python
import spatialmapkit as smk

files = smk.datasets.visium_p26()
spots = smk.io.read_10x_rna(files.counts)
cells = smk.io.read_10x_rna(files.reference)
xy, scale = smk.io.read_spot_positions(files.positions, files.scale)
reference, query, genes, test = smk.pp.prepare_spots(
    spots, cells, xy, bounds=(1840, 1490, 2560, 2190), heldout=files.heldout
)
```

The P26 bounds use registered image pixels. Replace them when switching slides. The two matrices are aligned by stable gene ID and matching symbol. Set `heldout` to your own list of symbols to change the validation panel. The returned `genes` and `test` contain stable IDs.
