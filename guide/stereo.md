# Stereo-seq in mouse thymus

## Introduction

Locate a local CellBin field and map it to other cells from the same thymus.

## Import packages

Prepare readers and the working directory.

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

Download the original STOmics CellBin file.

```python
gef=fetch("A02677B5.cellbin.gef","https://demo.stomicsdb.tech/A02677B5_Mouse_Thymus_Stereo-CITE_FF_V1.0_DAPI/outs/A02677B5.cellbin.gef",750779319)
```

## Load and preprocess

Select 500 cells and a disjoint reference. Verify the sparse counts.

```python
with h5py.File(gef) as h:
    g = h["cellBin"]
    cells = g["cell"][:]
    symbols = pd.Index(g["gene"][:]["geneName"].astype(str))
    coords = np.column_stack((cells["x"],cells["y"])).astype(float)
    d = np.linalg.norm(coords-np.median(coords,axis=0),axis=1)
    ok = cells["geneCount"]>=40
    q = np.argsort(np.where(ok,d,np.inf))[:500]
    r = rng.choice(np.flatnonzero(ok & (d>d[q].max()+100)),1600,replace=False)
    rows = np.r_[q,r]
    ptr = cells["offset"].astype("int64")
    group = g["cellExp"]
    parts = []
    for start in range(0,len(cells),10000):
        selected = np.flatnonzero((rows>=start)&(rows<start+10000))
        if not selected.size: continue
        block = group[ptr[start]:ptr[start+10000] if start+10000<len(cells) else len(group)]
        for i in selected:
            j=rows[i]
            a=ptr[j]-ptr[start]
            z=block[a:a+int(cells["geneCount"][j])]
            parts.append((i,z["geneID"],z["count"]))
X = sp.csr_matrix((np.concatenate([x[2] for x in parts]),
                  (np.concatenate([np.full(len(x[1]),x[0]) for x in parts]),
                   np.concatenate([x[1] for x in parts]))),shape=(len(rows),len(symbols)))
np.testing.assert_array_equal(X.sum(1).A1,cells["expCount"][rows])
cols = np.flatnonzero(~symbols.duplicated(False)&(symbols!=""))
cols = cols[np.argsort(-X[len(q):,cols].sum(0).A1.astype(float))[:900]]
df = pd.DataFrame(X[:,cols].toarray(),index=cells["id"][rows].astype(str),columns=symbols[cols])
Q,R = df.iloc[:len(q)],df.iloc[len(q):]
xy = pd.DataFrame(coords[q],index=Q.index)
assay,title = None,"Stereo-seq thymus"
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
Query, reference, shared features 500 1600 900
```

```text
Gm42418  Cmss1  AY036118  Lars2  Cdk8
103595      221     32        12     10    12
103590       87     17         5      4     3
103609       33      4         1      2     0
```

```python
query_xy=xy.copy()
```

## Explore the tissue

Draw the original segmented polygons. The background shows segmentation without a stain.

```python
import pandas as pd, numpy as np, matplotlib.pyplot as plt, matplotlib as mpl
from matplotlib.patches import Rectangle
from matplotlib.collections import PolyCollection
from matplotlib.colors import LinearSegmentedColormap,Normalize
from PIL import Image
import tarfile,json
def bar(fig,ax,norm,cmap,label):
 c=fig.colorbar(mpl.cm.ScalarMappable(norm,cmap),ax=ax,orientation="horizontal",shrink=.73,pad=.025,aspect=25)
 c.outline.set_visible(False);c.ax.tick_params(labelsize=8,length=2);c.set_label(label,fontsize=9)
ink=LinearSegmentedColormap.from_list("ink",["#eff3ef","#99d7ca","#229a95","#134c65","#231839"])
amber=LinearSegmentedColormap.from_list("amber",["#fff6dd","#ffce59","#fa7344","#bb1949","#490540"])

import h5py
from PIL import ImageDraw

xy=np.c_[cells["x"],cells["y"]].astype(float)
d=np.linalg.norm(xy-np.median(xy,axis=0),axis=1)
q=np.sort(np.argsort(np.where(cells["geneCount"]>=40,d,np.inf))[:500])
with h5py.File(gef) as h:
 bounds=h["cellBin/cellBorder"][:]
start=xy.min(0)-40
extent=xy.max(0)+40-start
sc=2100/extent.max()
canvas=Image.new('RGB',tuple((extent*sc).astype(int)),'white')
draw=ImageDraw.Draw(canvas)
for v,c in zip(bounds,xy):
 poly=v[v[:,0]!=32767]
 if len(poly)>=3:draw.polygon(((poly+c-start)*sc).round().astype(int).ravel().tolist(),fill="#225565")
fig,axes=plt.subplots(1,2,figsize=(11,5.6),layout="constrained")
ax=axes[0]
ax.imshow(canvas,extent=(start[0],start[0]+extent[0],start[1]+extent[1],start[1]))
ax.set_title("Mouse thymus   /   208,334 segmented cells")
lo,hi=xy[q].min(0)-20,xy[q].max(0)+20
ax.add_patch(Rectangle(lo,*(hi-lo),fill=False,ec='#d65131',lw=2))
ax.axis("off")
ax=axes[1]
ps=[bounds[k][bounds[k][:,0]!=32767]+xy[k] for k in q]
vals=cells['expCount'][q]
norm=Normalize(0,vals.max())
ax.add_collection(PolyCollection(ps,facecolors=ink(norm(vals)),edgecolors='#596672',linewidths=.2))
ax.set(xlim=(lo[0],hi[0]),ylim=(hi[1],lo[1]))
ax.set_aspect("equal");ax.axis("off");ax.set_title("Selected region   /   500 cells")
bar(fig,ax,norm,ink,"RNA counts per segmented cell")
plt.show()
```

![Stereo-seq in mouse thymus, figure 1](_static/stereo-figure-1.png)

## Run mapping

Fit on the RNA panel.

```python
xy=query_xy
```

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
103595       195736  0.640601
103590        81451  0.652471
103609        68464  0.637758
103578       151344  0.658403
103586        77682  0.611865
```

## Transfer features

Reconstruct the total counts over the fitted features. This shows fit to training RNA.

```python
mapped=result.reconstruct(features=list(Q.columns)).to_df().loc[Q.index]
values=[Q.sum(1),mapped.sum(1)]
polygons={str(cells['id'][i]):p for i,p in zip(q,ps)}
```

## Visualize the results

Compare the same cells using one count scale.

```python
fig,axes=plt.subplots(1,2,figsize=(10,5),layout='constrained')
norm=Normalize(0,pd.concat(values).quantile(.99),clip=True)
for ax,v,label in zip(axes,values,['Measured RNA','Mapped RNA']):
 ax.add_collection(PolyCollection([polygons[i] for i in v.index],facecolors=ink(norm(v)),edgecolors='#596672',linewidths=.2))
 ax.set(xlim=(lo[0],hi[0]),ylim=(hi[1],lo[1]),title=label)
 ax.set_aspect('equal')
 ax.axis('off')
bar(fig,axes,norm,ink,'Panel counts per cell · P99 cap')
plt.show()
```

![Stereo-seq in mouse thymus, figure 2](_static/stereo-figure-2.png)
