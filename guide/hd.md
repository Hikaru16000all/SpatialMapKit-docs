# Visium HD in colorectal tissue

## Introduction

Map 8 µm P1CRC bins to Flex cells. Locate an epithelial and stromal interface and compare the fitted profiles with measured RNA.

## Import packages

Load the readers and prepare local storage.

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
```

```text
SpatialMapKit 0.2.2
```

## Download the data

Download [Visium HD](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8594567) and [Flex](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8594537).

```python
base = "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8594nnn/GSM8594567/suppl/GSM8594567_P1CRC_"
hd = fetch("hd_crc.h5", base+"filtered_feature_bc_matrix.h5",122378546)
positions = fetch("hd_positions.parquet.gz",base+"tissue_positions.parquet.gz",11000691)
flex = fetch("flex.h5","https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8594nnn/GSM8594537/suppl/GSM8594537_P2L1_P1CRC_BC1_count_filtered_feature_bc_matrix.h5",8374352)
position = run/"positions.parquet"
with gzip.open(positions,"rb") as src, position.open("wb") as dst:
    shutil.copyfileobj(src,dst)
```

```python
low=fetch('tissue_lowres_image.png.gz',base+'tissue_lowres_image.png.gz')
sf=fetch('scalefactors_json.json.gz',base+'scalefactors_json.json.gz')
```

## Load and preprocess

Select a contiguous 40 × 40 window with high counts in both marker groups. This selection uses measured RNA only. Remove bins without training counts.

```python
def tenx(path):
    with h5py.File(path) as h:
        g = h["matrix"]
        X = sp.csr_matrix((g["data"][:].astype("int32"), g["indices"][:],
                           g["indptr"][:]), shape=tuple(g["shape"][:][::-1]))
        return (X, pd.Index(g["barcodes"][:].astype(str)),
                pd.Index(g["features/name"][:].astype(str)),
                g["features/feature_type"][:].astype(str))

def panel(X, ids, features, rows, cols):
    return pd.DataFrame(X[rows][:, cols].toarray(), index=ids[rows], columns=features[cols])
X, ids, genes, kinds = tenx(hd)
Y, refids, refgenes, _ = tenx(flex)
pos = pd.read_parquet(position).set_index("barcode").loc[ids]
xy = pos[["pxl_col_in_fullres","pxl_row_in_fullres"]]
markers=['EPCAM','COL1A1','DCN']
cols=genes.get_indexer_for(markers)
assert len(cols)==3 and min(cols)>=0
grid=pos[['array_row','array_col']]//40
abundance=pd.DataFrame(X[:,cols].toarray(),index=ids,columns=markers)
groups=abundance.groupby([grid.array_row,grid.array_col])
totals=groups.sum()
balanced=np.minimum(totals.EPCAM,totals.COL1A1+totals.DCN)
tile=balanced[groups.size()>=1450].idxmax()
q=np.flatnonzero((grid.values==tile).all(1))
r = rng.choice(len(refids),4000,replace=False)
common = genes[~genes.duplicated(False)].intersection(refgenes[~refgenes.duplicated(False)])
qc, rc = genes.get_indexer_for(common), refgenes.get_indexer_for(common)
ix = np.argsort(-np.asarray(Y[r][:,rc].sum(0)).ravel().astype(float))[:800]
Q = panel(X, ids, genes, q, qc[ix])
R = panel(Y, refids, refgenes, r, rc[ix])
R.index = "Flex_" + R.index
title, assay = "P1CRC 8 um bins", None
```

```python
genes = Q.columns.intersection(R.columns, sort=False)
genes = genes[(R[genes].sum() > 0) & (Q[genes].sum() > 0)]
Q, R = Q[genes], R[genes]
Q, R = Q.loc[Q.sum(axis=1)>0], R.loc[R.sum(axis=1)>0]
xy = xy.loc[Q.index].copy()
xy.columns = ["x", "y"]
assert Q.index.is_unique and R.index.is_unique and Q.columns.is_unique
assert Q.index.intersection(R.index).empty
assert len(R) >= len(Q) > 0 and np.isfinite(xy.values).all()
print("Query, reference, shared features", len(Q), len(R), len(genes))
display(Q.iloc[:3,:5])
```

```text
Query, reference, shared features 1600 4000 799
```

```text
MT-CO3  MT-CO2  MT-ATP6  IGKC  MT-ND4L
s_008um_00065_00682-1       0       1        3     0        0
s_008um_00056_00684-1      18       8        7     0        2
s_008um_00055_00710-1      41      23       32     0        7
```

```python
assert set(markers)<=set(Q.columns)
```

## Explore the tissue

Use the registered low-resolution image for context. Each square in the RNA panels represents one observed bin.

```python
import io
from PIL import Image
from matplotlib.patches import Rectangle
from matplotlib.colors import Normalize
a=Image.open(io.BytesIO(gzip.open(low).read()))
field=xy.to_numpy()*json.load(gzip.open(sf))["tissue_lowres_scalef"]
lo,hi=field.min(0)-1,field.max(0)+1
fig,axes=plt.subplots(1,2,figsize=(11,5),layout='constrained')
for ax in axes:
 ax.imshow(a,interpolation='nearest')
 ax.add_patch(Rectangle(lo,*(hi-lo),ec='#00f9ff',lw=1.6,fill=False))
 ax.axis('off')
axes[0].set_title('Colorectal tissue')
axes[1].set(xlim=(lo[0]-30,hi[0]+30),ylim=(hi[1]+30,lo[1]-30),title='Selected field · 320 µm')
plt.show()
```

![Visium HD in colorectal tissue, figure 1](_static/hd-figure-1.png)

```python
from matplotlib.collections import PolyCollection
from scipy.spatial import cKDTree
step=np.median(cKDTree(field).query(field,k=2)[0][:,1])
polys=field[:,None,:]+step*np.array([[-.5,-.5],[.5,-.5],[.5,.5],[-.5,.5]])
def draw(ax,v,norm,label):
 ax.imshow(a,interpolation='nearest')
 palette=plt.get_cmap('viridis').copy()
 palette.set_bad((0,0,0,0))
 layer=PolyCollection(polys,array=np.ma.masked_equal(np.log1p(v.values),0),cmap=palette,norm=norm,edgecolors='none')
 ax.add_collection(layer)
 ax.set(xlim=(lo[0],hi[0]),ylim=(hi[1],lo[1]),title=label)
 ax.axis('off')
 return layer
fig,axes=plt.subplots(1,3,figsize=(12,4),layout='constrained')
for ax,g in zip(axes,markers):
 im=draw(ax,Q[g],Normalize(0,np.log1p(Q[g].max())),g+' / measured')
 fig.colorbar(im,ax=ax,orientation='horizontal',label='log(1 + RNA count)')
plt.show()
```

![Visium HD in colorectal tissue, figure 2](_static/hd-figure-2.png)

## Run mapping

Use distinct Flex profiles for the retained bins. A bin can intersect multiple cells.

```python
import anndata as ad

ref = ad.AnnData(R)
st = ad.AnnData(Q)
st.obsm["spatial"] = xy.to_numpy()
problem = smk.Mapping(ref, st, task="cell_unique")
prepared = problem.prepare(features="shared")
result = prepared.solve(method="cosine")
m = result.assignments.set_index("spatial_id").loc[Q.index]
assert m.reference_id.is_unique and m.reference_id.isin(R.index).all()
assert len(m) == len(Q)
out = run / "result"
out.mkdir()
m.to_csv(out / "mapping.csv")
display(m.head())
```

```text
reference_id     score
s_008um_00065_00682-1  Flex_GTAGTAGGTCATTTAGACTTTAGG-1  0.573511
s_008um_00056_00684-1  Flex_ATACTGTTCACACAAAACTTTAGG-1  0.583800
s_008um_00055_00710-1  Flex_ATTCGTCCAATGGCCGACTTTAGG-1  0.638841
s_008um_00075_00687-1  Flex_AACTGAGGTTAGTCTAACTTTAGG-1  0.550228
s_008um_00045_00702-1  Flex_GGATAGGCAATCGTTCACTTTAGG-1  0.587125
```

## Transfer features

Reconstruct three genes used for fitting. This is an in-sample comparison.

```python
pred=result.reconstruct(features=markers).to_df().loc[Q.index]
assert pred.index.equals(Q.index)
```

## Visualize the results

Keep the same coordinates and pooled scale capped at the 99th percentile in each column. Zero counts leave the H&E visible. The two assays have different count depths.

```python
fig,axes=plt.subplots(2,3,figsize=(12,8),layout='constrained')
for j,g in enumerate(markers):
 norm=Normalize(0,np.log1p(pd.concat([Q[g],pred[g]]).quantile(.99)),clip=True)
 for i,t in enumerate([Q,pred]):
  im=draw(axes[i,j],t[g],norm,g+[' / measured',' / mapped'][i])
 fig.colorbar(im,ax=axes[:,j],orientation='horizontal',label='log(1 + RNA count)')
plt.show()
```

![Visium HD in colorectal tissue, figure 3](_static/hd-figure-3.png)
