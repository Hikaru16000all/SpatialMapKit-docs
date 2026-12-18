# Choosing a mapping method

Three of the 24 methods below run through `smk.Mapping` in a fresh session. We fit all three on one Visium field. For the other 21, see the external workflows under Run mapping.

## Import packages

```python
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import spatialmapkit as smk
from PIL import Image
import gzip
```

## Download the data

Breast tumor sample P26 has [Visium spot RNA counts and tissue images (GSM10145012)](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM10145012) and [Xenium single-cell RNA counts (GSM10116355)](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM10116355) in NCBI GEO.

Download the count matrices, Visium coordinates, aligned tissue image and scale factors.

```python
files = smk.datasets.visium_p26()
```

## Load and preprocess

```python
spots = smk.io.read_10x_rna(files.counts)
cells = smk.io.read_10x_rna(files.reference)
xy, scale = smk.io.read_spot_positions(files.positions, files.scale)
window = (1840, 1490, 2130, 1780)

reference, query, genes, test = smk.pp.prepare_spots(
    spots, cells, xy, bounds=window, heldout=files.heldout,
    n_reference=1250, n_genes=1200, min_reference=300, min_spot=100, seed=50,
)
reference.obs["cell_type"] = smk.pp.cluster_reference(reference, genes, n_clusters=8)
print(query.shape, reference.shape)
```

```text
(127, 37062) (1250, 5101)
```

## Explore the tissue

```python
# These bounds use pixels of the P26 registered image.
image = np.asarray(Image.open(gzip.open(files.image)).convert("RGB"))
smk.pl.tissue(image, bounds=window, context=(850, 780, 3850, 3900),
              titles=("P26 / Breast tissue", "Visium / Selected field"))
plt.show()
```

![Choosing a mapping method, figure 1](_static/mapping_methods-figure-1.png)

## Run mapping

List interactive methods for mixed spots. This includes additional solvers outside the 24. The list checks API support only. Install both optional runtimes before running the whole notebook. The reference labels here come from RNA clustering.

```python
print([m["id"] for m in smk.methods.list(task="spot_capacity") if m["interactive"]])
```

```text
['pearson', 'cosine', 'cytospace', 'tangram_refinement', 'centered_cosine']
```

```python
capacity = smk.pp.estimate_cells_per_spot(query, method="cytospace", features=genes)
```

```python
problem = smk.Mapping(reference, query, task="spot_capacity").prepare(
    features=genes, capacity=capacity,
)
```

### Pearson

Match cells and spots with correlated expression profiles. Use this simple reference when the two assays share many informative genes.

```python
pearson = problem.solve(method="pearson")
print(len(pearson.assignments))
```

```text
570
```

### CytoSPACE

Fill spot capacities by minimizing the total assignment cost. Choose this for mixed spots with reference cell types or RNA clusters. Set `SMK_CYTOSPACE_PYTHON` to the [CytoSPACE](https://github.com/digitalcytometry/cytospace) interpreter. This example uses RNA clusters and the default R-based fraction estimator.

```python
cytospace = problem.solve(method="cytospace")
print(len(cytospace.assignments))
```

```text
570
```

### Tangram Refinement

Fit soft cell weights to spatial RNA with neighborhood and cell-type constraints. Use this for adjacent spots with coordinates and labeled reference cells. SpatialMapKit applies capacity after fitting. Set `SMK_TANGRAM_REFINEMENT_PYTHON` to a Python interpreter with [refined-tangram 0.1.0](https://github.com/daisybio/Tangram_Refinement_Strategies).

```python
tangram_refinement = problem.solve(method="tangram_refinement")
print(len(tangram_refinement.assignments))
```

```text
570
```

### External workflows

These entry points refer to upstream software and are not executed here. Follow each link for input objects and parameters. For distances choose minima, for similarities choose maxima. Embeddings need a matching step. To reuse an external solver in SpatialMapKit, wrap it with `smk.methods.register` under a new name and return labeled assignments or a spot-by-cell score table with higher scores for better matches. The registered `tangram` file workflow is separate from the interactive `tangram_refinement` solver.

#### Expression similarity

**[Euclidean](https://docs.scipy.org/doc/scipy/reference/generated/scipy.spatial.distance.cdist.html)** · Choose the closest expression vector when both assays are on a comparable scale.

`cdist(cells, spots, metric="euclidean")`

**[Spearman](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.spearmanr.html)** · Correlate gene ranks when assays preserve ordering better than magnitude. Tied zeros reduce information.

`spearmanr(cell, spot).statistic`

#### Shared representations and anchors

**[Harmony](https://github.com/immunogenomics/harmony)** · Correct assay effects in joint PCA space, then match neighbors when both assays contain similar populations.

`RunHarmony() → kNN`

**[LIGER](https://github.com/welch-lab/liger)** · Separate shared programs from assay-specific factors before matching cells across platforms.

`runINMF() → quantileNorm() → kNN`

**[Seurat Transfer](https://github.com/satijalab/seurat)** · Find anchors between a labeled reference and a query to transfer labels or expression.

`FindTransferAnchors() → TransferData()`

**[SpaGE](https://github.com/tabdelaal/SpaGE)** · Align principal directions and borrow expression from nearby cells for a small spatial panel.

`SpaGE()`

#### Spot composition and regional constraints

**[Cell2Spatial](https://github.com/lihuamei/Cell2Spatial)** · Estimate cell counts and match compatible cells to mixed spots when occupancy varies across tissue.

`runCell2Spatial()`

**[CellMap](https://github.com/liuhong-jia/CellMap)** · Use stable genes to estimate occupancy before assigning cells to multicellular spots.

`CellMap()`

**[CMAP](https://github.com/SuoLab-GZLab/CMAP)** · Infer tissue domains and predict domain membership for cells when tissue has distinct zones.

`doHMRF() → PredictDomain()`

**[Polyomino](https://github.com/JiekaiLab/Polyomino)** · Constrain cell placement across several regional scales when individual spots are noisy.

`Polyomino.allocate() → spot_matrix`

#### Optimal transport and spatial structure

**[Celloc](https://github.com/wwYinYin/Celloc)** · Learn transport weights between assays to recover cell locations or reconstruct mixed spots.

`paired_align()`

**[CellRefiner](https://github.com/XiangyuKuang/cellrefiner)** · Combine expression and geometry, then use physical forces for subspot positioning.

`spatial_mapping()`

**[novoSpaRc](https://github.com/rajewsky-lab/novosparc)** · Match expression distances to tissue geometry when spatial landmarks are sparse.

`Tissue.reconstruct()`

**[SIMO](https://github.com/ZJUFanLab/SIMO)** · Match features and neighborhood structures to place single-cell profiles in a spatial multi-omics workflow.

`alignment_1() → assign_coord_1()`

**[SpaOTsc](https://github.com/zcang/SpaOTsc)** · Use structured transport to balance marker agreement and spatial distances for a partial spatial atlas.

`spatial_sc.transport_plan()`

**[SpaTrio](https://github.com/ZJUFanLab/SpaTrio)** · Align neighborhood geometry and shared RNA to localize paired single-cell modalities.

`ot_alignment() → assign_coord()`

**[SWOT](https://github.com/GaoLabXDU/SWOT)** · Weight transport by spatial context when both spot composition and cell locations are needed.

`compute_transportplan() → swot_deconvolution() → swot_restruction()`

#### Learned and probabilistic maps

**[COME](https://github.com/cindyway/COME)** · Use contrastive training to learn cell contributions to spots across assays.

`pretrain_ae() → MapNet → Coefficient`

**[DEEPsc](https://github.com/fmaseda/DEEPsc)** · Train a neural similarity model on a spatial atlas for mapping noisy cell profiles.

`TrainDEEPsc → RunMatchingAlgorithms (MATLAB)`

**[STEM](https://github.com/WhirlFirst/STEM)** · Transfer learned representations to predict spot weights for single-cell RNA profiles.

`SOmodel → netsc2st`

**[Tangram](https://github.com/broadinstitute/Tangram)** · Optimize soft cell weights to reproduce measured spatial RNA. Use the weights to project other features.

`tg.pp_adatas() → tg.map_cells_to_space()`

## Transfer features

Use the CytoSPACE assignments to sum held-out counts per spot.

```python
markers = ["VIM", "EPCAM", "KRT5"]
```

**Reconstruct held-out expression**

```python
obs, pred = cytospace.expression_frames(test, reduce="sum", symbols=spots.var["symbol"])
```

## Visualize the results

```python
diameter = scale["spot_diameter_fullres"] * scale["regist_target_img_scalef"]
smk.pl.spatial_compare(obs, pred, markers, xy=xy, diameter=diameter,
                       image=image, bounds=window, cmap="YlOrRd", scale="panel")
plt.show()
```

![Choosing a mapping method, figure 2](_static/mapping_methods-figure-2.png)
