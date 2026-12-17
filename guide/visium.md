# Visium in mouse kidney

## Introduction

Map a whole mouse kidney section to individual segmented cells from another specimen. Compare measured spot RNA with the sum of matched reference counts for genes excluded from mapping.

## Import packages

Prepare a local cache and a reproducible random seed.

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
```

```text
SpatialMapKit 0.2.2
```

## Download the data

Download 10x Genomics V1 Mouse Kidney and the [GEO kidney reference](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM10122935).

```python
url='https://cf.10xgenomics.com/samples/spatial-exp/1.1.0/V1_Mouse_Kidney/V1_Mouse_Kidney_'
raw=fetch('V1_Mouse_Kidney_filtered_feature_bc_matrix.h5',url+'filtered_feature_bc_matrix.h5',11944462)
archive=fetch('V1_Mouse_Kidney_spatial.tar.gz',url+'spatial.tar.gz',7991948)
source='GSM10122935_47822-8'
name=source+'_cell_filtered_feature_cell_matrix.h5'
reference_path=fetch(name,'https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM10122nnn/GSM10122935/suppl/'+name,59337925)
```

## Load and preprocess

Exclude the renal test panel before depth filtering and feature selection. Keep 1,000 abundant shared training genes.

```python
def read_counts(path, selected=None):
    with h5py.File(path) as h:
        g=h['matrix']
        names=pd.Index(g['features/name'][:].astype(str))
        ids=g['barcodes'][:]
        X=sp.csr_matrix((g['data'][:].astype(np.int32),g['indices'][:],g['indptr'][:]),
                        shape=tuple(g['shape'][:][::-1]))
        if selected is not None:
            ix=np.flatnonzero(pd.Index(ids).isin(selected.to_numpy(dtype=ids.dtype)))
            X,ids=X[ix],ids[ix]
    obj=ad.AnnData(X,obs=pd.DataFrame(index=ids.astype(str)),var=pd.DataFrame(index=names))
    obj.var_names_make_unique()
    return obj

held='Kap Umod Gpx3 Aqp2 Aqp1 Egf Slc27a2 Pck1 Aldob Acsm2 Acy3 Tcn2 Lrp2 Miox Slc5a2 Calb1 Kcnj1 Slc12a3 Slc22a6 Clu Spp1 Atp6v1b1 Slc26a4 Krt8 Krt18 Igfbp7 Ass1'.split()
def training_depth(data):
    train=data.var_names.difference(held,sort=False)
    return data[:,train].X.sum(1).A1

reference=read_counts(reference_path)
depth=training_depth(reference)
pool=np.flatnonzero((depth>=50)&(depth<=3000))
reference=reference[rng.choice(pool,12000,replace=False)].copy()
reference.obs_names=source+':'+reference.obs_names
query=read_counts(raw)
shared=reference.var_names.intersection(query.var_names)
held=[g for g in held if g in shared]
training=shared.difference(held,sort=False)
total=reference[:,training].X.sum(0).A1
genes=training[np.argsort(-total)[:1000]]
assert not genes.intersection(held).size
Q=query[:,genes].to_df()
R=reference[:,genes].to_df()
R=R.loc[R.sum(1)>0]
assert Q.sum(1).gt(0).all()
print(Q.shape,R.shape)
```

```text
(1438, 1000) (12000, 1000)
```

## Explore the tissue

Use the Space Ranger scale and barcode positions for all 1,438 tissue spots.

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
 ax.set(xlim=(xy[5].min()-80,xy[5].max()+80),ylim=(xy[4].max()+80,xy[4].min()-80))
 ax.axis("off")
def overlay(ax,frame,g,norm):
 co=xy.loc[frame.index].values
 r=scale["spot_diameter_fullres"]*scale["tissue_hires_scalef"]/2
 from matplotlib.collections import EllipseCollection
 v=frame[g].values
 colors=amber(norm(v));colors[:,3]=np.clip(norm(v)*1.7,0,.95)
 ax.add_collection(EllipseCollection(2*r,2*r,0,units='xy',offsets=co,transOffset=ax.transData,facecolors=colors,linewidths=0))
assert Q.index.isin(xy.index).all()
fig,ax=plt.subplots(figsize=(6,6))
tissue(ax)
ax.set_title('Mouse kidney · Visium')
plt.show()
```

```text
(1438, 2) {'spot_diameter_fullres': 89.45675017406688, 'tissue_hires_scalef': 0.17699115, 'fiducial_diameter_fullres': 144.50705797349266, 'tissue_lowres_scalef': 0.053097345}
```

![Visium in mouse kidney, figure 1](_static/visium-figure-1.png)

## Run mapping

Compute cosine similarity from log counts. Use four distinct contributors per spot as a modeling assumption.

```python
scores,support=smk.methods.correlation_scores(np.log1p(Q.to_numpy()),np.log1p(R.to_numpy()),metric='cosine')
solution=smk.assign_spots(scores,support,Q.index,R.index,np.full(len(Q),4),capacity_source='user')
links=pd.DataFrame(solution.as_dict()['assignments'])
assert links.reference_id.is_unique and links.groupby('spatial_id').size().eq(4).all()
print(len(links))
```

```text
5752
```

## Transfer features

After solving, sum the four matched profiles. Rank withheld genes by spot-level Spearman correlation. Select three with detection in at least 8% of both panels. These are exploratory examples.

```python
assay=reference[:,held].to_df()
pred=assay.loc[links.reference_id].groupby(links.spatial_id.to_numpy()).sum().loc[Q.index]
obs=query[:,held].to_df().loc[Q.index]
rho=pred.corrwith(obs,method='spearman').sort_values(ascending=False)
eligible=(obs.gt(0).mean()>=.08)&(pred.gt(0).mean()>=.08)
markers=rho[eligible].dropna().head(3).index.tolist()
assert len(markers)==3
print(rho,markers)
```

```text
Acsm2       0.797183
Slc27a2     0.783448
Gpx3        0.782296
Kap         0.755744
Miox        0.741641
Pck1        0.732229
Ass1        0.667347
Aldob       0.665083
Acy3        0.634301
Lrp2        0.622569
Slc22a6     0.590331
Umod        0.501815
Tcn2        0.495508
Calb1       0.446223
Aqp1        0.439888
Kcnj1       0.411052
Slc5a2      0.377017
Clu         0.369071
Egf         0.342924
Slc12a3     0.322483
Spp1        0.278699
Slc26a4     0.266174
Aqp2        0.228799
Igfbp7      0.182180
Atp6v1b1    0.168451
Krt18       0.105022
Krt8        0.067364
dtype: float64 ['Acsm2', 'Slc27a2', 'Gpx3']
```

## Visualize the results

The two assays differ in depth. Each map uses its own 99th percentile to show relative spatial patterns without smoothing.

```python
fig,axes=plt.subplots(2,3,figsize=(11,9.5),layout='constrained')
for j,g in enumerate(markers):
 norm=Normalize(0,1)
 for i,t in enumerate([obs,pred]):
  ax=axes[i,j]
  tissue(ax)
  overlay(ax,t[[g]]/t[g].quantile(.99),g,norm)
  if i==0:ax.set_title(g,style='italic',fontsize=15)
  if not j:ax.text(-.05,.5,['Measured RNA','Predicted RNA'][i],rotation=90,weight='bold',fontsize=13,transform=ax.transAxes,va="center")
bar(fig,axes.ravel(),norm,amber,'Relative RNA counts   /   fraction of panel P99')
plt.show()
```

![Visium in mouse kidney, figure 2](_static/visium-figure-2.png)
