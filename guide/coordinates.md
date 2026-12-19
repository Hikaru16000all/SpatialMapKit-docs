# Continuous cell coordinates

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

![Continuous cell coordinates, figure 1](_static/coordinates-figure-1.png)

## Run mapping

Keep the Tangram Refinement assignments and the cell-to-spot probabilities. Use the training genes alone for all methods.

```python
capacity = smk.pp.estimate_cells_per_spot(query, method="cytospace", features=genes)
```

```python
problem = smk.Mapping(reference, query, task="spot_capacity").prepare(
    features=genes, capacity=capacity,
)
```

```python
result = problem.solve(method="tangram_refinement", seed=42)
print(len(result.assignments), result.assignments.spatial_id.nunique())
```

```text
570 127
```

## Infer continuous positions

Run this example with the private coordinate runtime. Set `SMK_COORDINATE_ROOT` to its root containing `methods` and `software`, `SMK_NATIVE_PYTHON` to the worker interpreter and `SMK_TANGRAM_REFINEMENT_PYTHON` to the refined-tangram interpreter. CMAP and CellTrek use Rscript. A method-specific setting such as `SMK_CELERY_PYTHON` overrides the shared worker.

The radius only flags predictions outside the original Visium capture disk. Coordinates remain in registered image pixels. No nuclei are matched.

```python
diameter = scale["spot_diameter_fullres"] * scale["regist_target_img_scalef"]
locate = result.refine_coordinates
options = dict(seed=50, radius=diameter / 2)
runs = {}
```

### Spot centers and experimental MSR

The default returns each assigned spot center. MSR estimates offsets from mapping scores and neighboring RNA without changing spot membership. Use the capture diameter in the same units as the coordinates. Segmentation is optional. With registered nuclei, `constraint="soft"` attracts positions toward nearby nuclei and `constraint="hard"` matches them one-to-one where possible.

Use MSR to explore possible arrangements within a spot. Across three Xenium datasets with simulated spots, continuous MSR did not reduce mean localization error relative to spot centers. Nuclear matching was close to chance. Avoid interpreting inferred positions as measured contacts or individual cell identities.

```python
assigned = locate()
msr = locate(method="msr", spot_diameter=diameter)
assert assigned[["reference_id", "spatial_id"]].equals(msr[["reference_id", "spatial_id"]])
print(msr.location_status.value_counts().to_dict())
```

```text
{'inferred': 553, 'low_information': 17}
```

```python
centers = pd.DataFrame(query.obsm["spatial"], index=query.obs_names, columns=["x", "y"])
highlight = ["CTGACGTCCTGGTTGG-1", "AAGTCGTTAATGCAGG-1", "CGAGTCGCACGCAGTA-1"]
smk.pl.coordinate_maps(
    centers, {"Assigned centers": assigned, "MSR (inferred)": msr}, image=image, bounds=(1790, 1440, 2180, 1830),
    highlight=highlight, diameter=diameter, um_per_unit=55 / diameter, scale_bar=100,
)
plt.show()
```

![Continuous cell coordinates, figure 2](_static/coordinates-figure-2.png)

### Spot-based positions

CMAP and CellRefiner use forces. SWOT samples a disk. SpaTrio uses expression correlations. Density moves the whole group by one shared offset.

```python
runs["CMAP"] = locate(method="cmap", **options)
runs["CellRefiner"] = locate(method="cellrefiner", **options)
runs["SWOT"] = locate(method="swot", **options)
runs["SpaTrio"] = locate(method="spatrio", **options)
runs["Density gradient"] = locate(method="density", **options)
```

### Weighted coordinates

The STEM-style calculation takes the weighted mean of the spot coordinates using the retained Tangram Refinement probabilities. It does not train a STEM model.

```python
runs["STEM weighting"] = locate(method="stem", **options)
```

### Section-wide prediction

These models learn positions from spatial RNA across the selected field. They can place cells far from the assigned spot.

```python
runs["CeLEry"] = locate(method="celery", **options)
runs["CellTrek"] = locate(method="celltrek", **options)
runs["scSpace"] = locate(method="scspace", **options)
```

## Compare the same field

The same colors track cells from three spots in every panel. Overlapping cells can share a dot. This section has no independent cell identity ground truth.

```python
smk.pl.coordinate_maps(
    centers, runs, image=image, bounds=(1790, 1440, 2180, 1830),
    highlight=highlight, diameter=diameter, um_per_unit=55 / diameter, scale_bar=100,
)
plt.show()
```

![Continuous cell coordinates, figure 3](_static/coordinates-figure-3.png)
