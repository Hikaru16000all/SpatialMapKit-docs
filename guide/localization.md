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
segmentation = smk.pp.segment_cells(
    query, method="cellpose_sam", model="cpsam_v2", image=dapi,
    origin=(left, top), scale=1, diameter=25, min_size=65, batch_size=8,
    cache=files.cache / "HPF_cpsam_v2_d25_min65.npz",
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

**Map reference cells to spatial locations**

```python
result = (
    smk.Mapping(reference, query, task="spot_capacity")
    .prepare(features=genes, capacity=capacity)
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

A spot assignment tells us which cells share a spot. It does not tell us which nucleus belongs to each cell. Keep the assignment fixed and choose one of three experimental ways to match cells to segmented nuclei. A nucleus can be used at most once. Cells without a match keep missing coordinates.

### What does a coordinate represent?

The original project had eight coordinate strategies. Five start from an assigned spot. Three predict a location on the whole section. A separate experiment used a weighted average of spatial coordinates. See the Continuous cell coordinates tutorial for all nine calls without segmentation.

#### Start from an assigned spot

| Strategy | How it places a cell | What to watch for |
| --- | --- | --- |
| [CMAP](https://github.com/SuoLab-GZLab/CMAP) | Resolve expression-based spring forces around the spot. | Neighboring expression provides direction. A segmented nucleus need not lie at the target. |
| [CellRefiner](https://github.com/XiangyuKuang/cellrefiner) | Balance particle attraction, repulsion and forces toward the assigned spot. | A plausible relative arrangement can still have the wrong orientation. |
| [SWOT](https://github.com/GaoLabXDU/SWOT) | Draw a random angle and sample a radius for uniform coverage of the disk. | This generates a possible layout without identifying individual nuclei. |
| [SpaTrio](https://github.com/ZJUFanLab/SpaTrio) | Weight neighboring coordinates by the correlation between a cell and local expression profiles. | The weighted position can lie between nuclei. |
| Density gradient | Shift the spot center toward higher neighboring cell counts. | Useful near a tissue boundary. Cells in one spot share the same shift. |

#### Predict a position across the section

- **[CeLEry](https://github.com/QihuangZhang/CeLEry)** learns coordinates from spatial RNA. The original direct predictor ignores spot membership. A separate experiment kept its prediction, clipped it to the spot edge, or pulled it toward the center using a smooth or exponential weight.
- **[CellTrek](https://github.com/navinlabcode/CellTrek)** embeds the reference and spatial data together. The project used a random forest to predict coordinates in this shared space.
- **[scSpace](https://github.com/ZJUFanLab/scSpace)** aligns the two assays with transfer component analysis and trains a neural network on measured positions.
- **[STEM](https://github.com/WhirlFirst/STEM) weighted coordinates** use the full cell-to-spot score vector as weights after normalization. This separate calculation requires more than the winning spot. With two equally weighted spots it returns their midpoint.

#### Match to segmented nuclei

For example, `native.solve(method="cellrefiner")` returns cell–spot pairs. To run the particle model separately, call `result.refine_coordinates(method="cellrefiner")`. With binary pairs, use `area_rank` if nuclear areas and reference RNA depth are available. The other two options also require candidate scores. Below we keep the same assignments and nuclei for all three calls.

### Neighborhood

If a cell also matches spots to the east, favor nuclei on the eastern side. This requires retained candidate scores and their meaning. Here higher scores mean greater similarity.

```python
direction = result.refine_coordinates(segmentation, method="neighborhood")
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
by_area = result.refine_coordinates(segmentation, method="area_rank")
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
refined = result.refine_coordinates(segmentation, method="neighborhood_area")
```

```python
print(refined.location_status.value_counts())
```

```text
location_status
inferred    4303
Name: count, dtype: int64
```

### Compare one spot

Track the same cell number across the three panels. The DAPI image and nuclear centers stay fixed. A change in number at a nucleus means the methods assigned different cells to it. The labels show inferred matches, not measured cell identities.

```python
runs = {"Neighborhood": direction, "Area rank": by_area, "Joint": refined}
smk.pl.compare_localizations(centers, runs, spot=sid, scale_bar=10, **geometry)
plt.show()
```

![Cells per spot and within-spot localization, figure 4](_static/localization-figure-4.png)

### From spot centers to inferred nuclei

```python
# Select four neighboring spots in the hippocampal field.
selected = centers[centers.x.between(10700, 11100) & centers.y.between(5500, 6190)].sort_values("y")
smk.pl.within_spot(selected, refined, bounds=(10570, 5460, 11180, 6270),
                   colors=["#52e6ff", "#ffb451", "#f484ce", "#9bea7a"], scale_bar=25, **geometry)
plt.show()
```

![Cells per spot and within-spot localization, figure 5](_static/localization-figure-5.png)
