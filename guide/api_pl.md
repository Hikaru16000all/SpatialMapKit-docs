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
