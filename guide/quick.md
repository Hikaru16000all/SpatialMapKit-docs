# Quick start with Visium

## Import packages

```python
from pathlib import Path
import os, sys, tempfile, json, subprocess, shutil, gzip
import numpy as np
import pandas as pd
import scipy.sparse as sp
import h5py
import matplotlib.pyplot as plt
import spatialmapkit as smk

print("SpatialMapKit", smk.__version__)
rng = np.random.default_rng(50)
cache = Path(os.getenv("SMK_RAW", "raw")).resolve()
cache.mkdir(exist_ok=True, parents=True)
run = Path(tempfile.mkdtemp(prefix="smk_", dir=".")).resolve()
print("Run folder", run.name)
%matplotlib inline


def fetch(name, url, size=None, interval=None):
    path = cache / name
    if not path.exists():
        part = run / (name + ".part")
        cmd = ["curl", "-fsSL", "--retry", "2", "--connect-timeout", "25"]
        if interval:
            cmd += ["--range", interval, "--max-filesize", str(size)]
        subprocess.run(cmd + [url, "-o", str(part)], check=True)
        if size and part.stat().st_size != size:
            raise ValueError(f"Size mismatch: {name}")
        shutil.move(part, path)
        print("Download", name)
    else:
        print("Cached file", name)
    if size and path.stat().st_size != size:
        raise ValueError(f"Check {name} version")
    return path


import anndata as ad
import tarfile, json
from PIL import Image
import tarfile, json
```

```text
SpatialMapKit 0.3.1.dev0
```

## Download the data

Breast tumor sample P26 has [Visium spot RNA counts and tissue images (GSM10145012)](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM10145012) and [Xenium single-cell RNA counts (GSM10116355)](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM10116355) in NCBI GEO.

Download the count matrices, Visium coordinates, aligned tissue image and scale factors.

```python
def geo(name, size):
    sample = name.split("_")[0]
    url = (
        "https://ftp.ncbi.nlm.nih.gov/geo/samples/"
        + sample[:-3]
        + "nnn/"
        + sample
        + "/suppl/"
        + name
    )
    return fetch(name, url, size)


prefix = "GSM10145012_P26_Vis_"
raw = geo(prefix + "raw_feature_bc_matrix.h5", 66238613)
positions = geo(prefix + "spatial_tissue_positions.csv.gz", 188215)
image_file = geo(prefix + "spatial_aligned_tissue_image.jpg.gz", 1582204)
factors = geo(prefix + "spatial_scalefactors_json.json.gz", 201)
sc = geo("GSM10116355_P26_Xe5k_cell_feature_matrix.h5", 167930832)
```

## Load and preprocess

```python
def counts(path):
    with h5py.File(path) as f:
        g = f["matrix"]
        ids = pd.Index(g["barcodes"][:].astype(str))
        names = pd.Index(g["features/name"][:].astype(str))
        stable = pd.Index(g["features/id"][:].astype(str))
        keep = (
            g["features/feature_type"][:] == b"Gene Expression"
        ) & ~names.duplicated(False)
        matrix = sp.csr_matrix(
            (g["data"][:].astype("int32"), g["indices"][:], g["indptr"][:]),
            shape=tuple(g["shape"][:][::-1]),
        )
    assert stable.is_unique and ids.is_unique
    return ad.AnnData(
        matrix[:, keep],
        obs=pd.DataFrame(index=ids),
        var=pd.DataFrame({"symbol": names[keep]}, index=stable[keep]),
    )


spots = counts(raw)
cells = counts(sc)
shared = spots.var_names.intersection(cells.var_names)
symbols = spots.var.loc[shared, "symbol"]
shared = shared[symbols.eq(cells.var.loc[shared, "symbol"])]
held = "EPCAM KRT8 KRT19 KRT5 MUC1 ERBB2 CDH1 GATA3 FABP7 S100A8 S100A9 DCN LUM FN1 ACTA2 TAGLN VIM PECAM1 VWF CD74 HLA-DRA CD3E CD79A MS4A1 CD68 LYZ CXCL14 CXCL12 SFRP2 POSTN FAP".split()
test = shared[symbols.loc[shared].isin(held)]
train = shared.difference(test, sort=False)
assert len(test) > 20 and train.intersection(test).empty
scale = json.load(gzip.open(factors))
pos = pd.read_csv(positions, index_col="barcode")
xy = (
    pos.loc[pos.in_tissue == 1, ["pxl_col_in_fullres", "pxl_row_in_fullres"]]
    * scale["regist_target_img_scalef"]
)
window = (1840, 1490, 2560, 2190)
x, y, u, w = window
field = xy[xy.iloc[:, 0].between(x, u) & xy.iloc[:, 1].between(y, w)]
query = spots[field.index].copy()
depth = cells[:, train].X.sum(1).A1
pool = np.flatnonzero(depth >= 300)
reference = cells[rng.choice(pool, 5000, replace=False)].copy()
total = reference[:, train].X.sum(0).A1
genes = train[np.argsort(-total.astype(float))[:1200]]
query = query[query[:, genes].X.sum(1).A1 >= 100].copy()
from sklearn.cluster import KMeans
from sklearn.decomposition import TruncatedSVD
from sklearn.preprocessing import normalize
from threadpoolctl import threadpool_limits

query.obsm["spatial"] = xy.loc[query.obs_names].to_numpy()
with threadpool_limits(limits=2):
    z = TruncatedSVD(20, random_state=50).fit_transform(
        normalize(reference[:, genes].X)
    )
    labels = KMeans(8, n_init=5, random_state=50).fit_predict(z)
reference.obs["cell_type"] = ["cluster" + str(i) for i in labels]
assert not genes.intersection(test).size
print(query.shape, reference.shape)
```

```text
(742, 37062) (5000, 5101)
```

## Explore the tissue

```python
# These bounds use pixels of the P26 registered image.
image = np.asarray(Image.open(gzip.open(image_file)).convert("RGB"))
smk.pl.tissue(image, bounds=window, context=(850, 780, 3850, 3900),
              titles=("P26 / Breast tissue", "Visium / Selected field"))
plt.show()
```

![Quick start with Visium, figure 1](_static/quick-figure-1.png)

## Run mapping

**Set the capacity of each spot**

```python
capacity = smk.pp.estimate_cells_per_spot(query, method="cytospace", features=genes)
```

**Map reference cells to spatial locations**

```python
mapping = smk.Mapping(reference, query, task="spot_capacity")
result = mapping.prepare(features=genes, capacity=capacity).solve(method="cytospace")
```

```python
print(len(result.assignments))
```

```text
3334
```

## Transfer features

```python
markers = ["VIM", "EPCAM", "KRT5"]
obs = query[:, test].to_df()
```

**Reconstruct held-out expression**

```python
prediction = result.reconstruct(features=list(test), reduce="sum")
```

```python
pred = prediction.to_df()
missing = ~prediction.obs.prediction_valid
pred.loc[missing, :] = np.nan
obs.columns = pred.columns = symbols.loc[test].to_numpy()
assert obs.index.equals(pred.index) and set(markers).issubset(obs.columns)
```

## Visualize the results

```python
diameter = scale["spot_diameter_fullres"] * scale["regist_target_img_scalef"]
smk.pl.spatial_compare(obs, pred, markers, xy=xy, diameter=diameter,
                       image=image, bounds=window, cmap="YlOrRd", scale="panel")
plt.show()
```

![Quick start with Visium, figure 2](_static/quick-figure-2.png)
