# Datasets and readers

```{py:function} spatialmapkit.datasets.list(track=None)
List example IDs. Filter by real_visium or single_res.
```

```{py:function} spatialmapkit.datasets.info(name)
Inspect sources and expected download size without loading counts.
```

```{py:function} spatialmapkit.datasets.fetch(name, *, cache_dir=None)
Download original inputs into a cache and return paths.
```

```{py:function} spatialmapkit.datasets.load(name, *, variant='tutorial', cache_dir=None)
Prepare the reference and spatial RNA on a common feature panel.
```

```{py:function} spatialmapkit.io.read_visium(counts, positions)
Read filtered H5 counts with a position CSV or spatial tar archive.
```

```{py:function} spatialmapkit.io.read_visium_hd(counts, positions)
Combine binned counts with tissue_positions.parquet.
```

```{py:function} spatialmapkit.io.read_xenium(counts, cells)
Read RNA from cell_feature_matrix.h5 and centroids from cells.csv.gz.
```

```{py:function} spatialmapkit.io.read_stereoseq(counts, coordinates, *, xy=('x', 'y'))
Read exported cell or bin counts and coordinates indexed by unique spatial IDs.
```

```{py:function} spatialmapkit.io.read_merfish(counts, coordinates, *, xy=('Centroid_X', 'Centroid_Y'))
Read gene counts and centroid columns keyed by cell.
```

```{py:function} spatialmapkit.io.read_cosmx(counts, coordinates, *, xy=('CenterX_global_px', 'CenterY_global_px'))
Use globally unique cell IDs across fields of view. Supply the matching coordinate columns.
```
