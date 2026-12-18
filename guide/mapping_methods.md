# Choosing a mapping method

Choose the task first. Three methods use a shared spot capacity in this example. The other 21 use their own assignment rules through isolated runners. Both workflows use the same P26 training genes.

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

### Supply a capacity for each spot

Select `spot_capacity` when you know how many cells to place at each spot. We estimate this once using training RNA. The reference labels come from RNA clustering. The catalog lists API support, including additional methods outside this guide.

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

### Use each method’s own assignments

Select `native` to run an external solver with its own assignment rules. Omit capacity. The input contains only training counts, reference labels and spatial coordinates. A reference may appear at several spots, and some spots may remain empty.

Install the private H5AD runner suite (tested with 0.5.91) and the methods you plan to use. Set `SMK_NATIVE_RUNNERS` to its directory of `run_<method>.py` files and `SMK_NATIVE_PYTHON` to the worker interpreter. Override either per method, for example with `SMK_TANGRAM_PYTHON`. Harmony, LIGER, Seurat Transfer, CellMap, Cell2Spatial and CMAP need R packages. DEEPsc needs MATLAB. Use `rscript=` or `matlab=` for an executable outside PATH.

The exported pairs can be native assignments or a discrete selection from scores. Check `mapped.provenance["strategy"]` and `mapped.provenance["primary_export"]`. Each cell–spot pair counts once. The example prints the number of assignments and the number of occupied spots.

Choose one method below. The example runs Tangram. Each entry in the guide shows the replacement call.

The notebook runs Pearson, CytoSPACE, Tangram Refinement and Tangram. All 21 native calls were also tested separately on this field. On Windows, the adapter uses serial R dispatch for CellMap and the newer Scanpy random-bit interface for SIMO and SpaTrio with Scanpy 1.10.3. DEEPsc uses the MATLAB sources under `software/DEEPsc` or `SMK_DEEPSC_SOURCE`.

```python
native = smk.Mapping(reference, query, task="native").prepare(features=genes)
print([m["id"] for m in smk.methods.list(task="native")])
```

```text
['tangram', 'euclidean', 'spearman', 'spage', 'celloc', 'cellrefiner', 'come', 'novosparc', 'polyomino', 'simo', 'spaotsc', 'spatrio', 'stem', 'swot', 'harmony', 'liger', 'seurattransfer', 'cellmap', 'cell2spatial', 'cmap', 'deepsc']
```

```python
mapped = native.solve(method="tangram")
print(len(mapped.assignments), mapped.assignments.spatial_id.nunique())
```

```text
570 127
```

#### Expression similarity

**[Euclidean](https://docs.scipy.org/doc/scipy/reference/generated/scipy.spatial.distance.cdist.html)** · Choose the closest expression vector when both assays are on a comparable scale.

`native.solve(method="euclidean")`

**[Spearman](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.spearmanr.html)** · Correlate gene ranks when assays preserve ordering better than magnitude. Tied zeros reduce information.

`native.solve(method="spearman")`

#### Shared representations and anchors

**[Harmony](https://github.com/immunogenomics/harmony)** · Correct assay effects in joint PCA space, then match neighbors when both assays contain similar populations.

`native.solve(method="harmony")`

**[LIGER](https://github.com/welch-lab/liger)** · Separate shared programs from assay-specific factors before matching cells across platforms.

`native.solve(method="liger")`

**[Seurat Transfer](https://github.com/satijalab/seurat)** · Find anchors between a labeled reference and a query to transfer labels or expression.

`native.solve(method="seurattransfer")`

**[SpaGE](https://github.com/tabdelaal/SpaGE)** · Align principal directions and borrow expression from nearby cells for a small spatial panel.

`native.solve(method="spage")`

#### Spot composition and regional constraints

**[Cell2Spatial](https://github.com/lihuamei/Cell2Spatial)** · Estimate cell counts and match compatible cells to mixed spots when occupancy varies across tissue.

`native.solve(method="cell2spatial")`

**[CellMap](https://github.com/liuhong-jia/CellMap)** · Use stable genes to estimate occupancy before assigning cells to multicellular spots.

`native.solve(method="cellmap")`

**[CMAP](https://github.com/SuoLab-GZLab/CMAP)** · Infer tissue domains and predict domain membership for cells when tissue has distinct zones.

`native.solve(method="cmap")`

**[Polyomino](https://github.com/JiekaiLab/Polyomino)** · Constrain cell placement across several regional scales when individual spots are noisy.

`native.solve(method="polyomino")`

#### Optimal transport and spatial structure

**[Celloc](https://github.com/wwYinYin/Celloc)** · Learn transport weights between assays to recover cell locations or reconstruct mixed spots.

`native.solve(method="celloc")`

**[CellRefiner](https://github.com/XiangyuKuang/cellrefiner)** · Combine expression and geometry, then use physical forces for subspot positioning.

`native.solve(method="cellrefiner")`

**[novoSpaRc](https://github.com/rajewsky-lab/novosparc)** · Match expression distances to tissue geometry when spatial landmarks are sparse.

`native.solve(method="novosparc")`

**[SIMO](https://github.com/ZJUFanLab/SIMO)** · Match features and neighborhood structures to place single-cell profiles in a spatial multi-omics workflow.

`native.solve(method="simo")`

**[SpaOTsc](https://github.com/zcang/SpaOTsc)** · Use structured transport to balance marker agreement and spatial distances for a partial spatial atlas.

`native.solve(method="spaotsc")`

**[SpaTrio](https://github.com/ZJUFanLab/SpaTrio)** · Align neighborhood geometry and shared RNA to localize paired single-cell modalities.

`native.solve(method="spatrio")`

**[SWOT](https://github.com/GaoLabXDU/SWOT)** · Weight transport by spatial context when both spot composition and cell locations are needed.

`native.solve(method="swot")`

#### Learned and probabilistic maps

**[COME](https://github.com/cindyway/COME)** · Use contrastive training to learn cell contributions to spots across assays.

`native.solve(method="come")`

On this P26 field, COME assigned all 1,250 cells to one spot. On a larger field, only two of 742 spots received cells. Avoid using these assignments for spatial reconstruction.

**[DEEPsc](https://github.com/fmaseda/DEEPsc)** · Train a neural similarity model on a spatial atlas for mapping noisy cell profiles.

`native.solve(method="deepsc")`

**[STEM](https://github.com/WhirlFirst/STEM)** · Transfer learned representations to predict spot weights for single-cell RNA profiles.

`native.solve(method="stem")`

**[Tangram](https://github.com/broadinstitute/Tangram)** · Optimize soft cell weights to reproduce measured spatial RNA. Use the weights to project other features.

`native.solve(method="tangram")`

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
