# Plotting

```{py:function} spatialmapkit.pl.mapping(result, color='score', **kwargs)
Plot assignment counts or mean scores as a technical check.
```

```{py:function} spatialmapkit.pl.spatial(data, features, *, library_id=None, library_key='library_id', ax=None, **kwargs)
Plot numeric features from X or observations. Select a library for multi-section data.
```

```{py:function} spatialmapkit.pl.composition(data, groups, **kwargs)
Display estimated cell-type proportions for selected groups.
```

```{py:function} spatialmapkit.pl.compare(measured, predicted, features, *, library_id=None, library_key='library_id', scale='shared_per_feature', ax=None, **kwargs)
Align spatial IDs and coordinates, then draw measured and predicted values with shared per-feature scales.
```

## Tissue overlays

Use `smk.pl.segmentation(spatial, segmentation)` to inspect centroids, `smk.pl.capacity(spatial, capacity)` for spot counts and `smk.pl.spatial(refined, color="cell_type")` for inferred positions.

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

### Spatial geometry

| Input | Arguments | Example |
| --- | --- | --- |
| Cells or nuclei | `xy` as an indexed x, y table | [ATAC](atac.md) |
| Circular spots | `xy` and `diameter` in the same units | [Visium](visium.md) |
| Label image | `mask` and positive `mask_ids` in measured row order | [CosMx](cosmx.md) |
| Ordered vertices | `footprints=smk.pl.outlines(boundaries, ids=measured.index)` | [Protein](protein.md) |
| Reconstructed bins | `footprints=smk.pl.bin_footprints(bins, ids, side=side, scale=scale)` | [Visium HD](hd.md) |
| CellBin borders | `footprints=smk.pl.cellbin_field(xy, borders, selection, counts, ids=ids)` | [Stereo-seq](stereo.md) |

Use one geometry at a time. Array coordinates follow measured row order. The bin ID Series maps each measured cell ID to its original bin owner. The CellBin helper accepts all GEF cell IDs in file order and returns the selected footprints.

### Display options

- `image` provides a registered background. Use `extent=(left, right, bottom, top)` for image placement and `bounds=(left, top, right, bottom)` for a crop in the same coordinate system.
- `scale_bar` is in micrometers. Set `um_per_unit` to micrometers per coordinate unit when drawing in pixels.
- `transform` accepts `"log1p"`, `"sqrt"` or `"linear"`. The default cap is the pooled 99th percentile. Set `percentile=100` to use the maximum.
- `cmap` accepts a Matplotlib colormap, a list of colors, `"teal"` or `"fluorescence"`. Use `labels` for the two row titles. The function returns a two-dimensional array of Matplotlib axes.
- `smk.pl.tissue` shows the image and an optional region. `smk.pl.read_crop` reads a tile window from a grayscale TIFF. `smk.pl.composite` combines two registered channels.
- `smk.pl.marker_overlay` outlines positive cells for multiple markers. `smk.pl.footprint_scores` colors reconstructed bin footprints by mapping score.
- `smk.pl.nuclear_outlines`, `smk.pl.nuclear_capacity` and `smk.pl.within_spot` show the [localization workflow](localization.md). `smk.pl.mapped_nuclei` shows inferred labels with matched nucleus crops.

- `smk.pl.compare_localizations(centers, runs, spot=sid, **geometry)` tracks assignment IDs across inferred nuclear positions on a single registered field. Supply a dictionary of panel titles and refinement tables for the same spot assignments.
- `smk.pl.coordinate_maps(centers, runs, image=image, bounds=bounds, highlight=ids, diameter=diameter)` compares continuous positions at the same scale. Rings mark the original spots. Each panel uses identical assignment IDs.
