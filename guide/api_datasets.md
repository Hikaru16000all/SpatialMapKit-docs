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

## Original example files

The functions below return named paths. The default download directory is `SMK_RAW` or `./raw`. A cache hit reuses the file. For assets with a declared size, a size mismatch stops the request. See each tutorial for provider citations and terms.

| Example | Data returned |
| --- | --- |
| [P26](quick.md) | Visium counts, positions, image, scale, Xenium reference and held-out symbols |
| [Mouse brain](visium.md) | Section counts, spatial archive, TIFF, Allen reference and annotation paths |
| [Visium HD](hd.md) | Bin counts, mapping, positions, scale, image, published cell counts and reference |
| [Stereo-seq](stereo.md) | CellBin GEF and held-out symbols |
| [Xenium](xenium.md) and [protein](protein.md) | Counts, cells, DAPI and boundary parquet |
| [CosMx](cosmx.md) | Two-field expression prefix, metadata, image and mask |
| [MERFISH](merfish.md) | Expression and DAPI overview |
| [Slide-tags](atac.md) | RNA, peaks, coordinates and hg38 gene annotation |

For the default Allen sample, `files.reference` and `files.annotations` may be empty when `files.subset` and `files.atlas` are already cached. For a different panel or sample, request `full_reference=True` and pass `cache=None` to the Allen readers.

```{py:function} spatialmapkit.datasets.visium_brain(*, annotations=True, cache_dir=None, full_reference=False)
Fetch the 10x brain section and Allen HPF RNA, reusing the fixed 30,000-cell subset when present.
```

```{py:function} spatialmapkit.datasets.visium_p26(*, cache_dir=None)
Download paired P26 breast Visium and Xenium assets from GEO.
```

```{py:function} spatialmapkit.datasets.visium_hd_kidney(*, cache_dir=None)
Download kidney HD 2 µm bins, published segmentation and reference counts.
```

```{py:function} spatialmapkit.datasets.stereo_bulb(*, cache_dir=None)
Download the mouse olfactory bulb CellBin GEF.
```

```{py:function} spatialmapkit.datasets.slide_tags(*, cache_dir=None)
Download Slide-tags melanoma RNA, ATAC, nuclear coordinates and hg38 refGene.
```

```{py:function} spatialmapkit.datasets.merfish_visp(*, cache_dir=None)
Download the Allen VISp expression table and DAPI overview.
```

```{py:function} spatialmapkit.datasets.cosmx_lung(*, cache_dir=None)
Fetch Lung5 FOV 1 morphology and the expression prefix covering FOVs 1 and 2.
```

```{py:function} spatialmapkit.datasets.xenium_kidney(*, cache_dir=None)
Fetch selected members of the Xenium kidney RNA and protein archive.
```

## Reading original files

Use local paths independently of the named examples. Counts are observations by features. Coordinates in `obsm["spatial"]` follow x, y order.

```{py:function} spatialmapkit.io.read_visium_section(counts, archive, *, library='visium')
Read 10x counts and legacy Space Ranger spatial.tar.gz using stable gene IDs.
```

```{py:function} spatialmapkit.io.read_hpf(path, features, *, cache=None, n_cells=30000, seed=50)
Read an ID-ordered Allen CSR subset with bounded source chunks.
```

```{py:function} spatialmapkit.io.read_allen_annotations(path, cell_ids, *, cache=None)
Align Allen labels to cell IDs, leaving missing labels unassigned.
```

```{py:function} spatialmapkit.io.read_10x_rna(path)
Read 10x RNA by stable ID and omit ambiguous gene symbols.
```

```{py:function} spatialmapkit.io.read_spot_positions(positions, factors, *, scale_key='regist_target_img_scalef')
Read in-tissue positions in registered image units.
```

```{py:function} spatialmapkit.io.read_10x_counts(path, selected=None)
Read a 10x matrix with unique symbols and optional barcode selection.
```

```{py:function} spatialmapkit.io.read_hd_bins(counts, mapping_path, position_path, scale_path, *, published, tile_index, tile_size=230, bin_range=(5, 100), library='visium_hd')
Read Space Ranger 2 µm bins with vendor membership and full-resolution coordinates.
```

```{py:function} spatialmapkit.io.read_ome_overview(dapi, *, level=3)
Read a pyramid level and the physical dimensions of square OME pixels.
```

```{py:function} spatialmapkit.io.read_xenium_assays(counts, cells)
Read Xenium cell RNA and align optional antibody measurements by barcode.
```

```{py:function} spatialmapkit.io.read_slide_tags(rna, peaks, coords)
Read matched RNA and ATAC RDS files using Rscript, Matrix and SeuratObject.
```

```{py:function} spatialmapkit.io.read_cellbin(gef)
Read a CellBin GEF, preserving relative polygons and cell identifiers.
```

```{py:function} spatialmapkit.io.read_cosmx_fields(counts, metadata, image, mask, *, fovs=(1, 2), partial=False)
Check coverage for requested fields and registration for the first field.
```

```{py:function} spatialmapkit.io.read_merfish_image(file, photo, *, size=None)
Read the count table and DAPI overview at the specified display size.
```
