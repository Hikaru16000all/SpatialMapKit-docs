# MERFISH in visual cortex

## Import packages

```python
from pathlib import Path
import os, subprocess

raw = Path(os.environ.get("SMK_RAW", "raw")).resolve()
raw.mkdir(exist_ok=True, parents=True)


def download(filename, url, size=None):
    path = raw / filename
    if not path.exists():
        subprocess.run(
            ["curl", "-fsSL", "--retry", "3", url, "-o", str(path)], check=True
        )
    if size is not None and path.stat().st_size != size:
        raise ValueError(f"Unexpected file size for {filename}")
    return path


import numpy as np
import pandas as pd
import tifffile
from PIL import Image
import spatialmapkit as smk
from anndata import AnnData
from scipy.ndimage import map_coordinates
from scipy.optimize import differential_evolution
import matplotlib.pyplot as plt
```

## Download the data

The [Allen VISp SpaceTx release](https://github.com/spacetx-spacejam/data) provides MERFISH single-cell RNA counts, cell coordinates and a stitched DAPI projection of mouse visual cortex.

Retrieve expression and imaging data from the same specimen.

```python
base = "https://s3.amazonaws.com/starfish.data.spacetx/spacejam2/MERFISH_Allen_VISp/"
file = download("fixed_1001844875.csv", base + "fixed_1001844875.csv", 1536640)
photo = download("DAPI_Overview.tif", base + "DAPI_Overview.tif", 841150632)
```

## Load and preprocess

```python
table = pd.read_csv(file)
xy = table[["x_um", "y_um"]].to_numpy()
tissue = Image.fromarray(tifffile.imread(photo)).resize(
    (1956, 2150), Image.Resampling.BOX
)
field = np.array(tissue)
assert len(table) == 2399
```

```python
fit = np.random.default_rng(7).choice(len(xy), 1500, replace=False)
test = np.setdiff1d(np.arange(len(xy)), fit)
u = xy - xy.min(0)


def project(v):
    sx, sy, dx, dy = v
    return u / [sx, sy] + [dx, dy]


def brightness(v, ids):
    return map_coordinates(field, project(v)[ids, ::-1].T, order=1).mean()


v = differential_evolution(
    lambda v: -brightness(v, fit),
    [(1.055, 1.145), (1.07, 1.15), (-8, 115), (-4, 130)],
    seed=42,
    popsize=12,
    maxiter=100,
).x
controls = [brightness(v + [0, 0, d, 0], test) for d in [-20, 20]]
print(v, brightness(v, test), controls)
assert brightness(v, test) > 1.5 * max(controls)
pixels = project(v)
```

```text
[1.07839569 1.07868533 7.36163481 7.87802944] 8698.362625139043 [np.float64(3326.436040044494), np.float64(3151.845383759733)]
```

```python
panel = table.columns[2 : table.columns.get_loc("area")]
markers = ["Gad2", "Slc17a7"]
train = panel.difference(markers, sort=False)
counts = table[train].copy()
counts.index = "cell_" + table.index.astype(str)
eligible = np.flatnonzero(counts.sum(1).values > 0)
print("Excluded for zero training counts:", len(table) - len(eligible))
ids = np.random.default_rng(50).permutation(eligible)
q, r = ids[:799], ids[799:]
st, ref = AnnData(counts.iloc[q]), AnnData(counts.iloc[r])
st.obsm["spatial"] = xy[q]
```

```text
Excluded for zero training counts: 23
```

## Explore the tissue

```python
# The 99.7th percentile controls DAPI display contrast in this field only.
plt.figure(figsize=(6, 6))
plt.imshow(field, cmap="bone", vmin=0, vmax=np.percentile(field, 99.7))
plt.axis("off")
plt.show()
```

![MERFISH in visual cortex, figure 1](_static/merfish-figure-1.png)

## Run mapping

**Map reference cells to spatial locations**

```python
run = smk.Mapping(ref, st).prepare().solve()
```

## Transfer features

```python
assay = table[markers].set_axis(counts.index)
measured = assay.loc[st.obs_names]
```

**Transfer features by reference cell ID**

```python
predicted = run.transfer(assay.loc[ref.obs_names]).to_df()
```

## Visualize the results

```python
# Keep the same field and coordinate limits for observed and predicted values.
fig, axes = plt.subplots(1, 3, figsize=(13, 5.4), layout="constrained")
for ax, title in zip(axes, ["VISp  /  DAPI", "Measured RNA", "Transferred RNA"]):
    ax.imshow(field, cmap="bone", vmin=0, vmax=np.percentile(field, 99.7))
    ax.set_title(title, weight="bold")
    ax.axis("off")
for ax, frame in zip(axes[1:], [measured, predicted]):
    for gene, color in zip(markers, ["#ffba39", "#33eabb"]):
        loc = pixels[q][frame[gene].values > 0]
        ax.scatter(
            *loc.T, s=21, edgecolors=color, facecolors="none", linewidths=1, label=gene
        )
axes[2].legend(loc="lower right")
plt.show()
```

![MERFISH in visual cortex, figure 2](_static/merfish-figure-2.png)
