# Visium in human breast cancer

## Introduction

Reconstruct regional RNA expression in a human breast tumor using an external single-cell tumor reference. Withhold epithelial, stromal and immune genes from the fit.

## Import packages

Initialize the cache and fix the sampling seed.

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
import tarfile,json
```

```text
SpatialMapKit 0.2.2
```

## Download the data

Download 10x Genomics V1 Breast Cancer, block A section 1, and [GSM5966804](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5966804). The samples are not paired.

```python
name='V1_Breast_Cancer_Block_A_Section_1'
url='https://cf.10xgenomics.com/samples/spatial-exp/1.1.0/'+name+'/'+name+'_'
raw=fetch(name+'_filtered_feature_bc_matrix.h5',url+'filtered_feature_bc_matrix.h5',28201028)
archive=fetch(name+'_spatial.tar.gz',url+'spatial.tar.gz',9960960)
filename='GSM5966804_CID4660_CID4664_CID4676_RNA_Counts.tar.gz'
sc=fetch(filename,'https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5966nnn/GSM5966804/suppl/'+filename,243347798)
```

## Load and preprocess

Read the filtered RNA matrix and keep human gene symbols. Select a continuous field at the right edge of the section so each spot can use three distinct source cells. Remove the candidate panel before depth filtering and selecting shared features.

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

held='EPCAM KRT8 KRT18 KRT19 KRT14 KRT5 MUC1 ERBB2 CDH1 TACSTD2 GATA3 SCGB2A2 FABP7 S100A8 S100A9 COL1A1 COL3A1 COL1A2 DCN LUM SPARC FN1 ACTA2 TAGLN VIM PECAM1 VWF CD74 HLA-DRA CD3D CD3E CD79A MS4A1 CD68 LYZ C1QA C1QB APOE IGKC JCHAIN IGHG1 IGHA1 CXCL14 CXCL12 MGP SFRP2 POSTN FAP'.split()
import scipy.io as sio
with tarfile.open(sc) as t:
    def member(name):
        return gzip.open(t.extractfile('RNA/filtered_feature_bc_matrix/'+name+'.gz'))
    features=pd.read_csv(member('features.tsv'),sep='\t',header=None)
    ids=pd.read_csv(member('barcodes.tsv'),header=None)[0]
    matrix=sio.mmread(member('matrix.mtx')).T.tocsr()
names=pd.Index(features[1].str.removeprefix('GRCh38_'))
valid=features[1].str.startswith('GRCh38_').values & (features[2].values=='Gene Expression') & ~names.duplicated(False)
reference=ad.AnnData(matrix[:,valid],obs=pd.DataFrame(index='sc_'+ids.astype(str)),var=pd.DataFrame(index=names[valid]))
query=read_counts(raw)
shared=reference.var_names.intersection(query.var_names)
held=[g for g in held if g in shared]
training=shared.difference(held,sort=False)
training=training[~training.str.startswith(('MT-','RPL','RPS'))]
depth=reference[:,training].X.sum(1).A1
pool=np.flatnonzero(depth>=250)
reference=reference[rng.choice(pool,min(15000,len(pool)),replace=False)].copy()
total=reference[:,training].X.sum(0).A1
genes=training[np.argsort(-total)[:1500]]
assert len(held)>=30 and not genes.intersection(held).size
with tarfile.open(archive) as t:
    loc=pd.read_csv(t.extractfile('spatial/tissue_positions_list.csv'),header=None,index_col=0)
    sf=json.load(t.extractfile('spatial/scalefactors_json.json'))['tissue_hires_scalef']
pixels=loc.loc[query.obs_names,[5,4]]*sf
window=(1080,570,1690,1260)
use=pixels[5].between(window[0],window[2])&pixels[4].between(window[1],window[3])
query=query[use.to_numpy()].copy()
Q=query[:,genes].to_df()
R=reference[:,genes].to_df()
R=R.loc[R.sum(1)>0]
assert Q.sum(1).gt(0).all() and len(R)>=3*len(Q)
print(Q.shape,R.shape)
```

```text
(883, 1500) (6188, 1500)
```

## Explore the tissue

The cyan box marks 883 spots across dark and pale regions. We selected this field after exploring a larger field with two contributors per spot. The results describe this region only. The display uses registered image pixels.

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
 colors=amber(norm(v));colors[:,3]=np.clip(np.where(v>0,.95,0),0,.95)
 ax.add_collection(EllipseCollection(2*r,2*r,0,units='xy',offsets=co,transOffset=ax.transData,facecolors=colors,linewidths=0))
assert Q.index.isin(xy.index).all()
fig,ax=plt.subplots(figsize=(6,6))
tissue(ax)
ax.set_title('Human breast carcinoma · Visium')
x,y,u,w=window
ax.add_patch(Rectangle((x,y),u-x,w-y,ec='cyan',lw=1.8,fill=False))
plt.show()
def tissue(ax):
 ax.imshow(a)
 ax.set(xlim=(x-12,u+12),ylim=(w+12,y-12))
 ax.axis('off')
```

```text
(3798, 2) {'spot_diameter_fullres': 177.48170171293427, 'tissue_hires_scalef': 0.08250825, 'fiducial_diameter_fullres': 286.70121045935537, 'tissue_lowres_scalef': 0.024752475}
```

![Visium in human breast cancer, figure 1](_static/visium-figure-1.png)

## Run mapping

Use cosine similarity of log counts and assign three distinct reference cells per spot. This capacity is a modeling choice.

```python
scores,support=smk.methods.correlation_scores(np.log1p(Q.to_numpy()),np.log1p(R.to_numpy()),metric='cosine')
solution=smk.assign_spots(scores,support,Q.index,R.index,np.full(len(Q),3),capacity_source='user')
links=pd.DataFrame(solution.as_dict()['assignments'])
assert links.reference_id.is_unique and links.groupby('spatial_id').size().eq(3).all()
print(len(links))
```

```text
2649
```

## Transfer features

Sum the three source counts at each spot. Rank genes by Spearman correlation across all spots. Require detection in at least 8% of spots in each assay. The selected examples favor well recovered features.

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
1
EPCAM      0.620433
CDH1       0.593363
KRT19      0.590646
KRT18      0.573877
TACSTD2    0.566503
MUC1       0.566242
GATA3      0.547020
ERBB2      0.524453
KRT8       0.514453
VIM        0.451260
CD74       0.442575
HLA-DRA    0.404631
S100A9     0.368478
MGP        0.364820
LYZ        0.280839
CD68       0.267105
S100A8     0.258999
FN1        0.254785
PECAM1     0.213529
CD3E       0.197551
C1QA       0.194694
C1QB       0.185917
VWF        0.175268
TAGLN      0.172286
COL1A1     0.157015
IGKC       0.146635
SCGB2A2    0.146421
DCN        0.141974
CD3D       0.137144
JCHAIN     0.136570
APOE       0.135024
ACTA2      0.132055
COL1A2     0.126161
KRT14      0.115903
KRT5       0.105388
FAP        0.088872
CD79A      0.077642
IGHG1      0.072513
COL3A1     0.063605
SFRP2      0.062243
LUM        0.052136
CXCL14     0.052021
CXCL12     0.050738
SPARC      0.025107
IGHA1      0.017306
POSTN      0.010708
MS4A1     -0.004050
FABP7           NaN
dtype: float64 ['EPCAM', 'CDH1', 'KRT19']
```

## Visualize the results

Top, measured RNA. Bottom, predicted RNA. Each panel uses log(1 + count) scaled by its own 99th percentile to compare patterns across sequencing depths. The high-expression region at lower right is visible in both rows. Predictions miss many weaker signals. No smoothing is used.

```python
fig,axes=plt.subplots(2,3,figsize=(11,8),layout='constrained')
for j,g in enumerate(markers):
 norm=Normalize(0,1)
 for i,t in enumerate([obs,pred]):
  ax=axes[i,j]
  tissue(ax)
  overlay(ax,np.log1p(t[[g]])/np.log1p(t[g].quantile(.99)),g,norm)
  if i==0:ax.set_title(g,style='italic',fontsize=15)
  if not j:ax.text(-.05,.5,['Measured RNA','Predicted RNA'][i],rotation=90,weight='bold',fontsize=13,transform=ax.transAxes,va="center")
bar(fig,axes.ravel(),norm,amber,'Relative log(1 + RNA counts)   /   fraction of panel P99')
plt.show()
```

![Visium in human breast cancer, figure 2](_static/visium-figure-2.png)
