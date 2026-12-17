# Stereo-seq in the mouse olfactory bulb

## Introduction

Map individual CellBin profiles from outside a local field to segmented cells inside it. Compare withheld RNA at cell and neighborhood scales within this section.

## Import packages

Use SpatialMapKit and the native GEF cell table.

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

Download the STOmics olfactory bulb CellBin file.

```python
gef=fetch("FP200009107_E414.cellbin.gef","https://demo.stomicsdb.tech/FP200009107_E414_Mouse_Olfactory_Bulb_Stereo-seq_FF_V1.2_DAPI/outs/FP200009107_E414.cellbin.gef",105970092)
```

## Load and preprocess

Remove the test genes before selecting cells or training features. Choose a field near the lateral margin and define fixed squares before mapping.

```python
with h5py.File(gef) as f:
 g=f['cellBin']
 cells=g['cell'][:]
 symbols=pd.Index(g['gene'][:]['geneName'].astype(str))
 z=g['cellExp'][:]
X=sp.csr_matrix((z['count'].astype('int32'),z['geneID'],np.r_[cells['offset'],len(z)]),shape=(len(cells),len(symbols)))
coords=np.c_[cells['x'],cells['y']].astype(float)

held='Apoe Ptgds Apod Gad1 Pcp4 Plp1 Snap25 Mbp Cst3 Gfap Aqp4 Omp Slc17a7 Th Calb1 Calb2 Gng13 Pvalb Cck Reln Tbr1 Camk2a Dcx Sox11 Rbfox3 S100b Nrn1 Stmn2 Cplx1 Slc6a1 Cnp Mog Syt1 Tuba1a Ckb'.split()
test=np.flatnonzero(symbols.isin(held))
train=np.flatnonzero(~symbols.isin(held))
assert symbols[test].is_unique
depth=X[:,train].sum(1).A1
d=np.linalg.norm(coords-[5100,7200],axis=1)
q=np.sort(np.argsort(np.where(depth>=180,d,np.inf))[:2600])
r=rng.choice(np.setdiff1d(np.flatnonzero(depth>=180),q),12000,replace=False)
ids=pd.Index(cells['id'].astype(str))
assert ids.is_unique and not np.intersect1d(q,r).size
genes=train[np.argsort(-X[r][:,train].sum(0).A1)[:1200]]
def frame(idx):
    return pd.DataFrame(X[idx][:,genes].toarray(),index=ids[idx])
Q,R=frame(q),frame(r)
tiles=np.floor(coords[q]/240).astype(int)
print(Q.shape,R.shape,len(test))
```

```text
(2600, 1200) (12000, 1200) 35
```

## Explore the tissue

The overview uses measured cell outlines. The inset shows total RNA per selected cell.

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
ax.set_title("Mouse olfactory bulb   /   38,585 segmented cells")
lo,hi=xy[q].min(0)-20,xy[q].max(0)+20
ax.add_patch(Rectangle(lo,*(hi-lo),fill=False,ec='#d65131',lw=2))
ax.axis("off")
ax=axes[1]
ps=[bounds[k][bounds[k][:,0]!=32767]+xy[k] for k in q]
vals=cells['expCount'][q]
norm=Normalize(0,vals.max())
ax.add_collection(PolyCollection(ps,facecolors=ink(norm(vals)),edgecolors='#596672',linewidths=.2))
ax.set(xlim=(lo[0],hi[0]),ylim=(hi[1],lo[1]))
ax.set_aspect("equal");ax.axis("off");ax.set_title("Selected region   /   2,600 cells")
bar(fig,ax,norm,ink,"RNA counts per segmented cell")
plt.show()
```

![Stereo-seq in the mouse olfactory bulb, figure 1](_static/stereo-figure-1.png)

## Run mapping

Project both groups into the same 16 RNA components and assign a distinct reference cell to each target by cosine similarity.

```python
from sklearn.preprocessing import normalize
from sklearn.decomposition import PCA
from threadpoolctl import threadpool_limits
def standardized(frame):
    z=np.log1p(1e4*normalize(frame.to_numpy(dtype=float),norm='l1'))
    return np.clip((z-z.mean(0))/np.maximum(z.std(0),.2),-4,4)

with threadpool_limits(limits=4):
    model=PCA(n_components=16,random_state=50)
    embedding=model.fit_transform(np.vstack([standardized(Q),standardized(R)]))
    scores,support=smk.methods.correlation_scores(embedding[:len(Q)],embedding[len(Q):],metric='cosine')

solution=smk.assign_cells(scores,support,Q.index,R.index)
links=pd.DataFrame(solution.as_dict()['assignments']).set_index('spatial_id').loc[Q.index]
assert links.reference_id.is_unique
print(links.shape)
```

```text
(2600, 2)
```

## Transfer features

Transfer raw counts using only the assigned IDs. Screen genes detected in over 4% of each group by cell-level Spearman correlation. Select the two strongest cell-level genes and Cck for its contrasting regional pattern. Cck has weaker single-cell agreement.

```python
assay=pd.DataFrame(X[:,test].toarray(),index=ids,columns=symbols[test])
obs=assay.loc[Q.index]
pred=assay.loc[links.reference_id].set_axis(Q.index)
def local(t):
    return t.groupby(list(tiles.T)).mean()
a,b=local(obs),local(pred)
eligible=(obs.gt(0).mean()>.04)&(pred.gt(0).mean()>.04)
def rank(t,u):
    return t.loc[:,eligible].corrwith(u.loc[:,eligible],method='spearman')
scores=pd.DataFrame({'cell':rank(obs,pred),'tile':rank(a,b)}).sort_values('cell',ascending=False)
markers=['Apod','Apoe','Cck']
print(scores)
```

```text
cell      tile
Apod     0.494844  0.743781
Apoe     0.402222  0.786814
Ptgds    0.323812  0.657711
Cck      0.243598  0.819105
Pcp4     0.240943  0.710739
Slc17a7  0.202687  0.617368
Gad1     0.188866  0.771184
Ckb      0.167217  0.728209
Syt1     0.161165  0.735166
Calb2    0.158646  0.711526
Snap25   0.156263  0.751715
Cst3     0.149503  0.164806
Plp1     0.139506  0.304693
Th       0.131849  0.637929
Tuba1a   0.096081  0.578901
Cplx1    0.071241  0.661670
Stmn2    0.060952  0.460523
Mbp      0.055765  0.609697
Rbfox3   0.037360  0.593054
Camk2a   0.035136  0.642743
Dcx      0.029036  0.513338
Slc6a1   0.025979  0.411431
S100b    0.015003  0.268869
```

## Visualize the results

Gray cells mark zero counts. First compare individual cells on the same outlines. Then compare means in fixed non-overlapping squares. Each cell contributes once. Neither view uses smoothing.

```python
polygons={str(cells['id'][i]):p for i,p in zip(q,ps)}
shapes=[polygons[cell] for cell in Q.index]
fig,axes=plt.subplots(2,3,figsize=(14,9),layout='constrained')
for j,g in enumerate(markers):
    norm=Normalize(0,max(1,pd.concat([obs[g],pred[g]]).quantile(.99)),clip=True)
    for i,t in enumerate([obs,pred]):
        ax=axes[i,j]
        colors=ink(.38+.62*norm(t[g].values))
        colors[t[g].values==0]=[.76,.79,.80,1]
        ax.add_collection(PolyCollection(shapes,facecolors=colors,edgecolors='none'))
        ax.set(xlim=(lo[0],hi[0]),ylim=(hi[1],lo[1]),title=g+[' / measured',' / predicted'][i])
        ax.set_aspect('equal')
        ax.axis('off')
    bar(fig,axes[:,j],norm,LinearSegmentedColormap.from_list('cell',ink(np.linspace(.38,1,256))),'Transcripts per cell · pooled P99 cap')
plt.show()
```

![Stereo-seq in the mouse olfactory bulb, figure 2](_static/stereo-figure-2.png)

```python
fig,axes=plt.subplots(2,3,figsize=(13,8),layout='constrained')
for j,g in enumerate(markers):
    norm=Normalize(0,max(a[g].max(),b[g].max()))
    for i,t in enumerate([a,b]):
        ax=axes[i,j]
        for (x,y),value in t[g].items():
            ax.add_patch(Rectangle((x,y),1,1,fc=ink(norm(value))))
        ax.autoscale_view()
        ax.invert_yaxis()
        ax.set_aspect('equal')
        ax.axis('off')
        ax.set_title(g+[' / measured',' / predicted'][i])
    bar(fig,axes[:,j],norm,ink,'Mean transcripts per cell · 240 × 240 coordinate units')
plt.show()
```

![Stereo-seq in the mouse olfactory bulb, figure 3](_static/stereo-figure-3.png)
