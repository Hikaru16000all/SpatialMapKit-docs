# Visium in mouse brain

## Introduction

Map two GSE113576 reference profiles to each spot in a central field. Compare RNA on the original 10x coronal section.

## Import packages

Prepare a local cache.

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

Retrieve the matrix, Space Ranger archive and reference.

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

Sample reference columns in chunks. Reserve Mbp, Gad1 and Slc17a7 from matching.

```python
refgenes = pd.Index(pd.read_csv(ann,sep="\t",header=None)[1])
barcodes = pd.Index(pd.read_csv(bar,sep="\t",header=None)[0])
idx=np.sort(rng.choice(len(barcodes),2400,replace=False))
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
(2400, 27998) 6437192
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
q=np.argsort(np.linalg.norm(coords-coords.median(),axis=1))[:300]
xy=coords.iloc[q]
shared=refgenes[~refgenes.duplicated(False)].intersection(genes[~genes.duplicated(False)])
rcols=refgenes.get_indexer_for(shared)
chosen=np.argsort(-Y[:,rcols].sum(0).A1.astype(float))[:750]
markers=["Mbp","Gad1","Slc17a7"]
keep=shared[chosen].difference(markers,sort=False)
Q=panel(X,ids,genes,q,genes.get_indexer_for(keep))
R=panel(Y,refids,refgenes,np.arange(len(idx)),refgenes.get_indexer_for(keep))
title="Visium coronal"
assay=None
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
Query, reference, shared features 300 2400 746
```

```text
Malat1  Plp1  mt-Co3  mt-Atp6  Meg3
GATGCGTCCTGCATTC-1       9   201     612      517    10
TCGAGACCAACACCGT-1      30   616     723      811     2
ACCATATCCGCAATAA-1      13   402     543      589     4
```

```python
query_xy=xy.copy()
```

## Explore the tissue

The cyan box locates the mapping field. Spot diameters follow the Space Ranger scale factors.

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
X,ids,names,_=tenx(raw)
obs=panel(X,ids,names,np.arange(len(ids)),names.get_indexer_for(['Hpca','Mbp']))
fig,axes=plt.subplots(1,3,figsize=(12,5.5),layout='constrained')
for i,(g,label) in enumerate([('',"Coronal section"),('Hpca','Hpca  /  hippocampal signal'),('Mbp','Mbp  /  myelinated tracts')]):
 ax=axes[i]; tissue(ax);ax.set_title(label,fontsize=12)
 if i:
  norm=Normalize(0,obs[g].quantile(.99),clip=True)
  overlay(ax,obs,g,norm)
  bar(fig,ax,norm,amber,"RNA counts  /  capped at P99")
 else:
  field=xy.loc[Q.index]
  ax.add_patch(Rectangle(field.min().to_numpy(),*(field.max()-field.min()),fill=False,lw=1.4,ec='cyan'))
plt.show()
```

![Visium in mouse brain, figure 1](_static/visium-figure-1.png)

## Run mapping

Use two distinct contributors per spot.

```python
image_xy=xy
xy=query_xy
```

```python
import anndata as ad

ref = ad.AnnData(R)
st = ad.AnnData(Q)
st.obsm["spatial"] = xy.to_numpy()
problem = smk.Mapping(ref, st, task="spot_capacity")
capacity = np.full(len(Q), 2, dtype=int)
prepared = problem.prepare(features="shared", capacity=capacity, capacity_source="user")
result = prepared.solve(method="cosine")
m = result.assignments.set_index("spatial_id").loc[Q.index]
assert m.reference_id.is_unique and m.reference_id.isin(R.index).all()
assert len(m) == 2 * len(Q)
out = run / "result"
out.mkdir()
m.to_csv(out / "mapping.csv")
display(m.head())
m = m.groupby(level=0).score.mean().reindex(Q.index).to_frame()
```

```text
reference_id     score
GATGCGTCCTGCATTC-1  ATAGACCAGGCCGAAT-4  0.895323
GATGCGTCCTGCATTC-1  AAATGCCTCACCACCT-2  0.901213
TCGAGACCAACACCGT-1  GTGTTAGCAGTCGTGC-2  0.893017
TCGAGACCAACACCGT-1  GCATGTACACAGTCGC-4  0.899634
ACCATATCCGCAATAA-1  TGGGAAGAGTACATGA-5  0.903074
```

## Transfer features

Sum the two source profiles for each withheld gene.

```python
assay=panel(Y,refids,refgenes,np.arange(len(idx)),refgenes.get_indexer_for(markers)).loc[R.index]
pred=result.transfer(assay,reduce='sum').to_df().loc[Q.index]
obs=panel(X,ids,names,q,names.get_indexer_for(markers)).loc[Q.index]
xy=image_xy
```

## Visualize the results

Compare relative patterns on the same field. Each panel uses its own 99th percentile because sequencing depths differ.

```python
fig,axes=plt.subplots(2,3,figsize=(12,8),layout="constrained")
for j,g in enumerate(markers):
 for i,t in enumerate([obs,pred]):
  ax=axes[i,j]
  tissue(ax)
  ax.set(xlim=(field[5].min()-20,field[5].max()+20),ylim=(field[4].max()+20,field[4].min()-20),title=g+[' / measured',' / transferred'][i])
  overlay(ax,t[[g]]/max(1,t[g].quantile(.99)),g,Normalize(0,1,clip=True))
bar(fig,axes.ravel(),Normalize(0,1),amber,'Fraction of panel P99')
plt.show()
```

![Visium in mouse brain, figure 2](_static/visium-figure-2.png)
