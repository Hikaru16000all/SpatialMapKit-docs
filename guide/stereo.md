# Stereo-seq in mouse thymus

## Introduction

Recover specific RNA patterns in a local field from disjoint reference cells in the same thymus. Each shaded polygon represents one original CellBin segmentation.

## Import packages

Initialize the raw file cache and sampling seed.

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

Download the STOmics A02677B5 thymus CellBin export.

```python
gef=fetch("A02677B5.cellbin.gef","https://demo.stomicsdb.tech/A02677B5_Mouse_Thymus_Stereo-CITE_FF_V1.0_DAPI/outs/A02677B5.cellbin.gef",750779319)
```

## Load and preprocess

Select 2,400 central cells with at least 40 detected genes and a separate reference pool. Exclude the test panel before selecting 900 matching genes.

```python
with h5py.File(gef) as h:
    g = h["cellBin"]
    cells = g["cell"][:]
    symbols = pd.Index(g["gene"][:]["geneName"].astype(str))
    coords = np.column_stack((cells["x"],cells["y"])).astype(float)
    d = np.linalg.norm(coords-np.median(coords,axis=0),axis=1)
    ok = cells["geneCount"]>=40
    q = np.argsort(np.where(ok,d,np.inf))[:2400]
    r = rng.choice(np.flatnonzero(ok & (d>d[q].max()+100)),10000,replace=False)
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
panel='Rag1 Rag2 Cd4 Cd8a Cd8b1 Tcf7 Ccr7 Satb1 Thy1 Cd3d Cd3e Trbc1 Trbc2 Lck Cd74 H2-Aa H2-Ab1 Cd24a Dntt Stmn1 Mki67 Top2a Pclaf Hmgb2 Tyms Tubb5 Ptma Krt5 Krt8 Ccl25 Ccl21a Cd44 Lyz2 Cd52 Il7r Lef1 Ccr9 Cd69 B2m H2-K1 H2-D1'.split()
test=cols[symbols[cols].isin(panel)]
cols=cols[~symbols[cols].isin(panel)]
cols = cols[np.argsort(-X[len(q):,cols].sum(0).A1.astype(float))[:900]]
df = pd.DataFrame(X[:,cols].toarray(),index=cells["id"][rows].astype(str),columns=symbols[cols])
Q,R = df.iloc[:len(q)],df.iloc[len(q):]
xy = pd.DataFrame(coords[q],index=Q.index)
assert not set(panel).intersection(Q.columns)
held=pd.DataFrame(X[:,test].toarray(),index=df.index,columns=symbols[test])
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
Query, reference, shared features 2400 10000 900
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

The overview locates the field. Total RNA counts show sampling depth only.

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
q=np.sort(np.argsort(np.where(cells["geneCount"]>=40,d,np.inf))[:2400])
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
ax.set_aspect("equal");ax.axis("off");ax.set_title("Selected region   /   2,400 cells")
bar(fig,ax,norm,ink,"RNA counts per segmented cell")
plt.show()
```

![Stereo-seq in mouse thymus, figure 1](_static/stereo-figure-1.png)

## Run mapping

Match each cell to a distinct reference using the remaining RNA.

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
103595       202453  0.651451
103590       181380  0.673704
103609       130941  0.615092
103578         2114  0.664890
103586        74932  0.644873
```

## Transfer features

Transfer the withheld transcripts. Rank by cell-level Spearman correlation and show three high-ranking genes detected in at least 5% of each group. These are exploratory examples.

```python
obs=held.loc[Q.index]
pred=result.transfer(held.loc[R.index]).to_df().loc[Q.index]
np.testing.assert_allclose(pred,held.loc[m.reference_id])
rho=pred.corrwith(obs,method='spearman').sort_values(ascending=False)
detected=(obs.gt(0).mean()>=.05)&(pred.gt(0).mean()>=.05)
markers=rho[detected].dropna().head(3).index.tolist()
print(rho.to_string(),markers)
```

```text
Cd44      0.300010
Ptma      0.169470
Rag1      0.132791
Trbc2     0.118304
Satb1     0.113416
Trbc1     0.098250
Hmgb2     0.075901
Ccl25     0.063620
Lef1      0.062577
H2-K1     0.059575
Cd8b1     0.055679
Tcf7      0.053802
H2-Ab1    0.052700
Thy1      0.048379
Ccr7      0.044472
B2m       0.037355
Stmn1     0.037018
Lck       0.033877
Cd8a      0.033475
Pclaf     0.032952
H2-Aa     0.031448
Ccr9      0.031408
Cd3e      0.031171
Tubb5     0.029180
Dntt      0.027967
H2-D1     0.026551
Top2a     0.019994
Cd3d      0.019280
Cd52      0.018750
Rag2      0.015674
Krt5      0.015499
Cd4       0.014968
Cd24a     0.009992
Ccl21a   -0.005731
Lyz2     -0.007887
Mki67    -0.011026
Il7r     -0.014078
Tyms     -0.015860
Cd69     -0.016721
Krt8     -0.022129
Cd74     -0.023301 ['Cd44', 'Ptma', 'Rag1']
```

## Visualize the results

First compare measured Rag1, Cd74 and Top2a across the entire thymus. They illustrate distinct expression patterns associated with receptor rearrangement, antigen presentation and cycling cells. Colors encode transcript counts in the original polygons. The box locates the smaller mapping experiment.

The final figure compares three withheld genes in that field. Each gene shares a count scale across rows. Gray indicates zero transcripts. White gaps lie outside the selected polygons. Single-cell agreement is modest and no spatial smoothing is applied.

```python
atlas=['Rag1','Cd74','Top2a']
indices=symbols.get_indexer_for(atlas)
assert len(indices)==3 and min(indices)>=0
counts=np.zeros((len(cells),3),dtype=np.int32)
with h5py.File(gef) as h:
    entries=h['cellBin/cellExp']
    for first in range(0,len(cells),10000):
        last=min(first+10000,len(cells))
        block=entries[ptr[first]:ptr[last] if last<len(cells) else len(entries)]
        owners=np.repeat(np.arange(first,last),cells['geneCount'][first:last].astype(int))
        for j,gid in enumerate(indices):
            hit=block['geneID']==gid
            np.add.at(counts[:,j],owners[hit],block['count'][hit])
fig,axes=plt.subplots(1,3,figsize=(15,5.5),layout='constrained')
for j,(ax,gene) in enumerate(zip(axes,atlas)):
    norm=Normalize(0,max(2,np.quantile(counts[:,j],.995)),clip=True)
    palette=(amber(norm(counts[:,j]))[:,:3]*255).astype('uint8')
    palette[counts[:,j]==0]=[225,231,234]
    layer=Image.new('RGB',canvas.size,'white')
    pen=ImageDraw.Draw(layer)
    for v,c,color in zip(bounds,coords,palette):
        poly=v[v[:,0]!=32767]
        if len(poly)>=3:
            pen.polygon(((poly+c-start)*sc).round().astype(int).ravel().tolist(),fill=tuple(map(int,color)))
    ax.imshow(layer,extent=(start[0],start[0]+extent[0],start[1]+extent[1],start[1]))
    ax.add_patch(Rectangle(lo,*(hi-lo),fill=False,ec='#003f57',lw=1.2))
    ax.set_title(gene+' / measured')
    ax.axis('off')
    bar(fig,ax,norm,amber,'Transcripts per cell · P99.5 cap, minimum 2')
plt.show()
```

![Stereo-seq in mouse thymus, figure 2](_static/stereo-figure-2.png)

```python
polygons={str(cells['id'][i]):p for i,p in zip(q,ps)}
shapes=[polygons[cell] for cell in Q.index]
fig,axes=plt.subplots(2,3,figsize=(14,9),layout='constrained')
for j,g in enumerate(markers):
    norm=Normalize(0,max(1,pd.concat([obs[g],pred[g]]).quantile(.99)),clip=True)
    for i,t in enumerate([obs,pred]):
        ax=axes[i,j]
        colors=ink(norm(t[g].values))
        colors[t[g].values==0]=[.91,.92,.93,1]
        ax.add_collection(PolyCollection(shapes,facecolors=colors,edgecolors='white',linewidths=.09))
        ax.set(xlim=(lo[0],hi[0]),ylim=(hi[1],lo[1]),title=g+[' / measured',' / predicted'][i])
        ax.set_aspect('equal')
        ax.axis('off')
    bar(fig,axes[:,j],norm,ink,'Transcripts per cell · pooled P99 cap')
plt.show()
```

![Stereo-seq in mouse thymus, figure 3](_static/stereo-figure-3.png)
