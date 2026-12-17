# Visium in mouse brain

## Introduction

Trace hippocampal and white matter patterns across an entire mouse brain section. Assign two reference profiles per spot and reconstruct RNA excluded from fitting.

## Import packages

Prepare a fresh output directory. The full score matrix has about 23 million entries.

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

Download the 10x adult mouse coronal section and the GSE113576 mouse preoptic reference.

```python
import tarfile
raw = fetch("coronal.h5","https://cf.10xgenomics.com/samples/spatial-exp/1.1.0/V1_Adult_Mouse_Brain/V1_Adult_Mouse_Brain_filtered_feature_bc_matrix.h5",21106953)
archive = fetch("coronal.tar.gz","https://cf.10xgenomics.com/samples/spatial-exp/1.1.0/V1_Adult_Mouse_Brain/V1_Adult_Mouse_Brain_spatial.tar.gz",9039745)
base="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE113nnn/GSE113576/suppl/GSE113576_"
mtx=fetch("GSE113576_matrix.mtx.gz",base+"matrix.mtx.gz",257106627)
ann=fetch("GSE113576_genes.tsv.gz",base+"genes.tsv.gz",217836)
bar=fetch("GSE113576_barcodes.tsv.gz",base+"barcodes.tsv.gz",126553)
```

## Load and preprocess

Sample 8,500 reference cells. Exclude twelve genes before computing similarity on the remaining panel.

```python
refgenes = pd.Index(pd.read_csv(ann,sep="\t",header=None)[1])
barcodes = pd.Index(pd.read_csv(bar,sep="\t",header=None)[0])
idx=np.sort(rng.choice(len(barcodes),8500,replace=False))
chunks=[]
for chunk in pd.read_csv(mtx,sep=r"\s+",comment="%",header=None,chunksize=1000000,dtype="int32"):
    chunks.append(chunk[chunk[1].isin(idx+1)])
a=pd.concat(chunks).to_numpy()
Y=sp.csr_matrix((a[:,2], (np.searchsorted(idx,a[:,1]-1),a[:,0]-1)),
                shape=(len(idx),len(refgenes)))
refids=barcodes[idx]
print(Y.shape, Y.nnz)
```

```text
(8500, 27998) 22907055
```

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
with tarfile.open(archive) as archive_file:
    with archive_file.extractfile("spatial/tissue_positions_list.csv") as f:
        pos = pd.read_csv(f,header=None,index_col=0)
X,ids,genes,_=tenx(raw)
coords=pos.loc[ids,[5,4]]
q=np.argsort(np.linalg.norm(coords-coords.median(),axis=1))[:]
xy=coords.iloc[q]
shared=refgenes[~refgenes.duplicated(False)].intersection(genes[~genes.duplicated(False)])
rcols=refgenes.get_indexer_for(shared)
chosen=np.argsort(-Y[:,rcols].sum(0).A1.astype(float))[:750]
markers=[g for g in 'Mbp Gad1 Slc17a7 Hpca Prox1 Ttr Pcp4 Cux2 Plp1 Snap25 Rbfox3 Camk2a'.split() if g in shared]
keep=shared[chosen].difference(markers,sort=False)
Q=panel(X,ids,genes,q,genes.get_indexer_for(keep))
R=panel(Y,refids,refgenes,np.arange(len(idx)),refgenes.get_indexer_for(keep))
title="Visium coronal"
assay=panel(Y,refids,refgenes,np.arange(len(idx)),refgenes.get_indexer_for(markers))
truth=panel(X,ids,genes,q,genes.get_indexer_for(markers))
assert not set(markers).intersection(Q.columns)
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
Query, reference, shared features 2702 8500 745
```

```text
Malat1  mt-Co3  mt-Atp6  Meg3  Ubb
GATGCGTCCTGCATTC-1       9     612      517    10   42
TCGAGACCAACACCGT-1      30     723      811     2   40
ACCATATCCGCAATAA-1      13     543      589     4   32
```

## Explore the tissue

Register all tissue spots using the original Space Ranger pixel scale.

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

with tarfile.open(archive) as t:
 a=np.asarray(Image.open(t.extractfile("spatial/tissue_hires_image.png")))
 scale=json.load(t.extractfile("spatial/scalefactors_json.json"))
 pos=pd.read_csv(t.extractfile("spatial/tissue_positions_list.csv"),header=None,index_col=0)
xy=pos.loc[pos[1]==1,[5,4]]*scale["tissue_hires_scalef"]
print(xy.shape,scale)
def tissue(ax):
 ax.imshow(a)
 ax.set(xlim=(265,1540),ylim=(1740,213))
 ax.axis("off")
def overlay(ax,frame,g,norm):
 co=xy.loc[frame.index].values
 r=scale["spot_diameter_fullres"]*scale["tissue_hires_scalef"]/2
 from matplotlib.collections import EllipseCollection
 v=frame[g].values
 colors=amber(norm(v));colors[:,3]=np.clip(norm(v)*1.7,0,.95)
 ax.add_collection(EllipseCollection(2*r,2*r,0,units='xy',offsets=co,transOffset=ax.transData,facecolors=colors,linewidths=0))
```

```text
(2702, 2) {'spot_diameter_fullres': 89.44395653112628, 'tissue_hires_scalef': 0.17011142, 'fiducial_diameter_fullres': 144.48639131951168, 'tissue_lowres_scalef': 0.051033426}
```

```python
fig,ax=plt.subplots(figsize=(5,6))
tissue(ax)
ax.set_title('Mouse brain · coronal section')
plt.show()
```

![Visium in mouse brain, figure 1](_static/visium-figure-1.png)

## Run mapping

Use exact cosine scores on log counts. Fill both slots per spot without reusing any reference cell.

```python
scores,support=smk.methods.correlation_scores(np.log1p(Q.to_numpy()),np.log1p(R.to_numpy()),metric="cosine")
solution=smk.assign_spots(scores,support,Q.index,R.index,np.full(len(Q),2),capacity_source="user")
links=pd.DataFrame(solution.as_dict()["assignments"])
assert links.reference_id.is_unique
assert links.groupby("spatial_id").size().eq(2).all()
print(len(links))
```

```text
5404
```

## Transfer features

Sum the two matched source counts by barcode. The displayed genes were selected after inspecting recovery across the panel.

```python
pred=assay.loc[links.reference_id].groupby(links.spatial_id.to_numpy()).sum().loc[Q.index]
obs=truth.loc[Q.index]
display(pred.corrwith(obs, method='spearman'))
```

```text
1
Mbp        0.539714
Gad1       0.369162
Slc17a7   -0.003212
Hpca       0.489816
Prox1      0.138486
Ttr       -0.004126
Pcp4       0.290853
Cux2       0.045008
Plp1       0.588215
Snap25     0.752674
Rbfox3     0.500069
Camk2a     0.329169
dtype: float64
```

## Visualize the results

Compare the hippocampal Hpca arc, Mbp tracts and broader Snap25 signal. Each panel is scaled by its own 99th percentile to show relative patterns across different sequencing depths. No spatial smoothing is applied.

```python
fig,axes=plt.subplots(2,3,figsize=(11,9.5),layout='constrained')
for j,g in enumerate(['Hpca','Mbp','Snap25']):
 norm=Normalize(0,1)
 for i,t in enumerate([obs,pred]):
  ax=axes[i,j]
  tissue(ax)
  overlay(ax,t[[g]]/t[g].quantile(.99),g,norm)
  if i==0:ax.set_title(g,style='italic',fontsize=15)
  if not j:ax.text(-.05,.5,['Measured RNA','Mapped RNA'][i],rotation=90,weight='bold',fontsize=13,transform=ax.transAxes,va="center")
bar(fig,axes.ravel(),norm,amber,'Relative RNA counts   /   fraction of panel P99')
plt.show()
```

![Visium in mouse brain, figure 2](_static/visium-figure-2.png)
