# Cells per spot and within-spot localization

A Visium spot collects RNA from several cells. Counting nuclei tells us how many cells to assign. Matching those cells to nuclei gives each one a possible position inside the spot.

## Import packages

```python
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import spatialmapkit as smk
import tifffile
plt.rcParams["figure.dpi"] = 140
```

## Download the data

This example uses [10x Genomics adult mouse brain coronal section 1](https://www.10xgenomics.com/datasets/adult-mouse-brain-section-1-coronal-stains-dapi-anti-neu-n-1-standard-1-1-0), with Visium RNA counts and registered DAPI and NeuN fluorescence images. The independent single-cell reference comes from the hippocampal formation (HPF) in the [Allen Brain Cell Atlas](https://alleninstitute.github.io/abc_atlas_access/), WMB-10Xv3, June 2023 ([Yao et al., Nature](https://doi.org/10.1038/s41586-023-06812-z)).

```python
files = smk.datasets.visium_brain(annotations=False)
```

## Load and preprocess

```python
section = smk.io.read_visium_section(files.counts, files.archive, library=files.library)
train, test = smk.pp.select_rna_panel(section, heldout=files.heldout, n_genes=1200)
left, top, right, bottom = 9800, 4250, 16500, 10350
region = smk.pp.crop_spots(section, (left, top, right, bottom), margin=200)

allen = smk.io.read_hpf(files.reference, train.append(test), cache=files.subset)
symbols = section.var["symbol"]
reference, query = smk.pp.training_pair(allen, region, train, test, symbols=symbols)
genes, held = symbols.loc[train].to_numpy(), symbols.loc[test].to_numpy()
Q, R = query[:, genes].to_df(), reference[:, genes].to_df()
panel = region[:, ~region.var.symbol.isin(files.heldout)].copy()
print(query.shape, reference.shape, len(held))
```

```text
(543, 1295) (30000, 1295) 95
```

## Explore the tissue

```python
# Use the same full-resolution crop for the DAPI mask and spot centers.
dapi = tifffile.memmap(files.image, page=0, mode="r")[top:bottom, left:right]
neun = tifffile.memmap(files.image, page=1, mode="r")[top:bottom, left:right]
scale = query.uns["spatial"][files.library]["scalefactors"]
um_per_px = 55 / scale["spot_diameter_fullres"]
extent = (left, right, bottom, top)


overview = smk.pl.composite(*[tifffile.memmap(files.image, page=i, mode="r")[::16, ::16] for i in (0, 1)])
background = smk.pl.composite(dapi[::4, ::4], neun[::4, ::4])
smk.pl.tissue(background, bounds=(left, top, right, bottom), extent=extent,
              overview=overview, overview_extent=(0, 24240, 24240, 0),
              um_per_unit=um_per_px, scale_bars=(1000, 250),
              titles=("Adult mouse brain / Visium", "Hippocampus / DAPI + NeuN"))
plt.show()
```

![Cells per spot and within-spot localization, figure 1](_static/localization-figure-1.png)

## Segment nuclei

```python
# This mask cache, pixel diameter and crop belong to the HPF field.
mask = files.cache / "HPF_cpsam_v2_d25_min65.npz"
if not mask.exists():
    segmentation = smk.pp.segment_cells(
        query,
        method="cellpose_sam",
        image=dapi.copy(),
        scale=1,
        origin=(left, top),
        model="cpsam_v2",
        diameter=25,
        min_size=65,
        batch_size=8,
    )
    np.savez_compressed(mask, labels=segmentation.labels)
else:
    with np.load(mask) as data:
        assert data["labels"].shape == dapi.shape
        segmentation = smk.pp.segment_cells(
            query, method="mask", labels=data["labels"], scale=1, origin=(left, top)
        )
smk.pl.nuclear_outlines(dapi, segmentation.labels, bounds=(800, 1260, 1480, 1920),
                         um_per_unit=um_per_px, scale_bar=25, title="Cellpose-SAM nuclei")
plt.show()
```

![Cells per spot and within-spot localization, figure 2](_static/localization-figure-2.png)

## Estimate cells per spot

The total sets how many cells to allocate. The counts per spot determine where they fit. We use nuclear counts for mapping and try the alternatives on the same region.

### Segmentation

Count a nucleus when its center falls inside the capture circle. Seven centers give the spot seven places for reference cells. A spot with no detected nuclei stays empty.

```python
capacity = smk.pp.estimate_cells_per_spot(
    query, method="segmentation", segmentation=segmentation
)
```

```python
print("Nuclei inside spots:", capacity.sum())
print("Spots without nuclei:", int((capacity == 0).sum()))


sid = "CCGGCGCATATTGGAT-1"
centers = pd.DataFrame(query.obsm["spatial"], index=query.obs_names, columns=["x", "y"])
geometry = dict(image=dapi, origin=(left, top), diameter=scale["spot_diameter_fullres"],
                um_per_unit=um_per_px, contrast=(2200, 105000))
smk.pl.nuclear_capacity(centers, capacity, segmentation.centroids, spot=sid,
                        overview=background, scale_bar=10, **geometry)
plt.show()
```

```text
Nuclei inside spots: 4303
Spots without nuclei: 18
```

![Cells per spot and within-spot localization, figure 3](_static/localization-figure-3.png)

### CytoSPACE

Fit a line from log-normalized RNA content to cell count. The default anchors the mean at five cells per spot before rounding down. Use all spatial genes except the held-out panel so that low-variance genes remain available for CellMap.

```python
estimate = smk.pp.estimate_cells_per_spot
estimates = {"segmentation": capacity}
estimates["cytospace"] = estimate(panel, method="cytospace", mean_cell_numbers=5)
print(estimates["cytospace"].head(3))
```

```text
AAACAGAGCGACTCCT-1    3
AAAGGGATGTAGCAAG-1    7
AAAGTCACTGATGTAA-1    4
Name: capacity, dtype: int64
```

### Cell2Spatial

Combine total RNA counts with the number of detected genes. Spots with high values on both scales set the reference for a range of one to ten cells.

```python
estimates["cell2spatial"] = estimate(panel, method="cell2spatial")
print(estimates["cell2spatial"].head(3))
```

```text
AAACAGAGCGACTCCT-1     4
AAAGGGATGTAGCAAG-1    10
AAAGTCACTGATGTAA-1     6
Name: capacity, dtype: int64
```

### CellMap

Sum counts for genes with low variance across spots. Twice the average stable-gene count suggests twice the specified mean cell count.

```python
estimates["cellmap"] = estimate(panel, method="cellmap", mean_cell_numbers=5)
print(estimates["cellmap"].head(3))
```

```text
AAACAGAGCGACTCCT-1    3
AAAGGGATGTAGCAAG-1    8
AAAGTCACTGATGTAA-1    4
Name: capacity, dtype: int64
```

### SWOT

A smaller fraction of undetected genes suggests more cells. The seed fixes random draws at the extremes. The gene panel affects this fraction.

```python
estimates["swot"] = estimate(panel, method="swot", seed=42)
print(estimates["swot"].head(3))
```

```text
AAACAGAGCGACTCCT-1    4
AAAGGGATGTAGCAAG-1    5
AAAGTCACTGATGTAA-1    3
Name: capacity, dtype: int64
```

### Tangram

Divide a known total among spots in proportion to RNA counts. Here only the total comes from the nuclei. A spot with 2% of the RNA receives about 2% of the cells.

```python
N = int(capacity.sum())
estimates["tangram"] = estimate(panel, method="tangram", total=N)
assert estimates["tangram"].sum() == N
print(estimates["tangram"].head(3))
```

```text
AAACAGAGCGACTCCT-1     5
AAAGGGATGTAGCAAG-1    16
AAAGTCACTGATGTAA-1     6
Name: capacity, dtype: int64
```

### SpaOTsc

Compare above-median expression patterns between each spot and reference cell. Aggregate their correlations into relative weights. Here Cell2Spatial supplies the total. Pass this total explicitly because SpaOTsc uses only shared genes. With identical panels, total_method="cell2spatial" computes it directly.

```python
estimates["spaotsc"] = estimate(
    query[:, genes],
    method="spaotsc",
    reference=reference,
    total=int(estimates["cell2spatial"].sum()),
)
assert estimates["spaotsc"].sum() == estimates["cell2spatial"].sum()
print(estimates["spaotsc"].head(3))
```

```text
AAACAGAGCGACTCCT-1    6
AAAGGGATGTAGCAAG-1    6
AAAGTCACTGATGTAA-1    6
Name: capacity, dtype: int64
```

### Fixed and custom counts

Use one integer everywhere or pass a Series indexed by spot ID. Here we reuse the nuclear counts in reverse row order to show how IDs align.

```python
estimates["fixed"] = estimate(panel, method="fixed", values=5)
estimates["custom"] = estimate(panel, method="custom", values=capacity.iloc[::-1])
assert estimates["custom"].equals(capacity)
table = pd.DataFrame(
    {key: value.to_numpy() for key, value in estimates.items()}, index=panel.obs_names
)
assert all(v.index.equals(panel.obs_names) for v in estimates.values())
print(table.iloc[:4].T.assign(total=table.sum()).to_string())
```

```text
AAACAGAGCGACTCCT-1  AAAGGGATGTAGCAAG-1  AAAGTCACTGATGTAA-1  AAATAACCATACGGGA-1  total
segmentation                   2                  20                   7                   2   4303
cytospace                      3                   7                   4                   4   2454
cell2spatial                   4                  10                   6                   6   3269
cellmap                        3                   8                   4                   4   2722
swot                           4                   5                   3                   5   1605
tangram                        5                  16                   6                   7   4303
spaotsc                        6                   6                   6                   6   3269
fixed                          5                   5                   5                   5   2715
custom                         2                  20                   7                   2   4303
```

## Run mapping

```python
assert R.index.equals(reference.obs_names) and not set(held).intersection(R.columns)
rna = smk.pp.center_rna(R)
st = query[:, genes].copy()
ref = reference[:, genes].copy()
st.X, ref.X = smk.pp.center_rna(Q), rna
```

**Register a centered cosine score**

```python
def centered_cosine(problem):
    return smk.methods.correlation_scores(
        problem.spatial.X, problem.reference.X, metric="cosine"
    )
```

```python
if "centered_cosine" not in {m["id"] for m in smk.methods.list()}:
    smk.methods.register(
        "centered_cosine", adapter=centered_cosine, version="1", tasks=["spot_capacity"]
    )
```

**Map reference cells to spatial locations**

```python
result = (
    smk.Mapping(ref, st, task="spot_capacity")
    .prepare(
        features=genes,
        capacity=capacity,
        capacity_source="image_estimate",
        transform=None,
    )
    .solve(method="centered_cosine", seed=50)
)
```

```python
print(f"{len(result.assignments):,} cells assigned to {(capacity > 0).sum()} spots")
```

```text
4,303 cells assigned to 525 spots
```

## Infer positions within each spot

Keep each cell in its assigned spot and match it to one detected nucleus. The three experimental methods use different clues to choose the pairing. Coordinates are inferred.

### Neighborhood

If a cell also matches spots to the east, favor nuclei on the eastern side. This requires retained candidate scores and their meaning. Here higher scores mean greater similarity.

```python
direction = result.refine_coordinates(
    segmentation=segmentation, method="neighborhood", semantics="similarity"
)
```

```python
print(direction.location_status.value_counts().to_string())
```

```text
location_status
inferred     4302
ambiguous       1
```

### Area rank

Pair cells with higher RNA counts with larger nuclei by rank within the spot. This assumes RNA abundance tracks nuclear area and needs no neighboring scores.

```python
labels, sizes = np.unique(segmentation.labels, return_counts=True)
positive = labels > 0
area = pd.Series(sizes[positive], index=labels[positive].astype(str))
depth = reference[:, genes].to_df().sum(axis=1)
```

```python
by_area = result.refine_coordinates(
    segmentation=segmentation,
    method="area_rank",
    object_area=area,
    reference_depth=depth,
)
```

```python
print(by_area.location_status.value_counts().to_string())
```

```text
location_status
inferred           4194
ambiguous            66
low_information      43
```

### Neighborhood and area rank

Combine distance from the inferred target with the mismatch in RNA and nuclear area ranks. The map below uses this joint assignment.

```python
refined = result.refine_coordinates(
    segmentation=segmentation,
    method="neighborhood_area",
    semantics="similarity",
    object_area=area,
    reference_depth=depth,
)
```

```python
assert refined.spatial_id.equals(result.assignments.spatial_id)
assert len(refined) == capacity.sum() and refined.nucleus_id.notna().all()
assert refined.nucleus_id.is_unique
assert (
    refined.spatial_id.value_counts()
    .reindex(query.obs_names, fill_value=0)
    .eq(capacity)
    .all()
)
print(refined.location_status.value_counts().to_string())
for positions in (direction, by_area, refined):
    assert positions.spatial_id.equals(result.assignments.spatial_id)
    assert positions.nucleus_id.notna().all() and positions.nucleus_id.is_unique
print(
    pd.DataFrame(
        {
            "direction": direction.nucleus_id,
            "area": by_area.nucleus_id,
            "joint": refined.nucleus_id,
        }
    )
    .loc[refined.spatial_id == sid]
    .to_string()
)
```

```text
location_status
inferred    4303
     direction  area joint
1629      2864  2864  2864
1630      3007  3134  3134
1631      2940  2814  2814
1632      3162  3045  3045
1633      2814  2940  2940
1634      3045  3162  3162
1635      3134  3007  3007
```

```python
# Select four neighboring spots in the hippocampal field.
selected = centers[centers.x.between(10700, 11100) & centers.y.between(5500, 6190)].sort_values("y")
smk.pl.within_spot(selected, refined, bounds=(10570, 5460, 11180, 6270),
                   colors=["#52e6ff", "#ffb451", "#f484ce", "#9bea7a"], scale_bar=25, **geometry)
plt.show()
```

![Cells per spot and within-spot localization, figure 4](_static/localization-figure-4.png)
