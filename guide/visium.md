# Quick start with Visium

## Import packages

Initialize readers and reproducible sampling.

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
```

```text
SpatialMapKit 0.2.2
```

## Download the data

Breast tumor sample P26 has [Visium spot RNA counts and tissue images (GSM10145012)](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM10145012) and [Xenium single-cell RNA counts (GSM10116355)](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM10116355) in NCBI GEO.

Download the count matrices, Visium coordinates, aligned tissue image and scale factors.

```python
def geo(name, size):
    sample=name.split('_')[0]
    url='https://ftp.ncbi.nlm.nih.gov/geo/samples/'+sample[:-3]+'nnn/'+sample+'/suppl/'+name
    return fetch(name,url,size)
prefix='GSM10145012_P26_Vis_'
raw=geo(prefix+'raw_feature_bc_matrix.h5',66238613)
positions=geo(prefix+'spatial_tissue_positions.csv.gz',188215)
image_file=geo(prefix+'spatial_aligned_tissue_image.jpg.gz',1582204)
factors=geo(prefix+'spatial_scalefactors_json.json.gz',201)
sc=geo('GSM10116355_P26_Xe5k_cell_feature_matrix.h5',167930832)
```

## Load and preprocess

Match unique gene identifiers and confirm their symbols. Reserve the full test panel before filtering and feature selection. Use the registered Visium pixel scale. Only expression enters the solver. The common sample code does not establish cell correspondence.

```python
def counts(path):
    with h5py.File(path) as f:
        g=f['matrix']
        ids=pd.Index(g['barcodes'][:].astype(str))
        names=pd.Index(g['features/name'][:].astype(str))
        stable=pd.Index(g['features/id'][:].astype(str))
        keep=(g['features/feature_type'][:]==b'Gene Expression') & ~names.duplicated(False)
        matrix=sp.csr_matrix((g['data'][:].astype('int32'),g['indices'][:],g['indptr'][:]),shape=tuple(g['shape'][:][::-1]))
    assert stable.is_unique and ids.is_unique
    return ad.AnnData(matrix[:,keep],obs=pd.DataFrame(index=ids),var=pd.DataFrame({'symbol':names[keep]},index=stable[keep]))

spots=counts(raw)
cells=counts(sc)
shared=spots.var_names.intersection(cells.var_names)
symbols=spots.var.loc[shared,'symbol']
shared=shared[symbols.eq(cells.var.loc[shared,'symbol'])]
held='EPCAM KRT8 KRT19 KRT5 MUC1 ERBB2 CDH1 GATA3 FABP7 S100A8 S100A9 DCN LUM FN1 ACTA2 TAGLN VIM PECAM1 VWF CD74 HLA-DRA CD3E CD79A MS4A1 CD68 LYZ CXCL14 CXCL12 SFRP2 POSTN FAP'.split()
test=shared[symbols.loc[shared].isin(held)]
train=shared.difference(test,sort=False)
assert len(test)>20 and train.intersection(test).empty
scale=json.load(gzip.open(factors))
pos=pd.read_csv(positions,index_col='barcode')
xy=pos.loc[pos.in_tissue==1,['pxl_col_in_fullres','pxl_row_in_fullres']]*scale['regist_target_img_scalef']
window=(1840,1490,2560,2190)
x,y,u,w=window
field=xy[xy.iloc[:,0].between(x,u)&xy.iloc[:,1].between(y,w)]
query=spots[field.index].copy()
depth=cells[:,train].X.sum(1).A1
pool=np.flatnonzero(depth>=300)
reference=cells[rng.choice(pool,16000,replace=False)].copy()
total=reference[:,train].X.sum(0).A1
genes=train[np.argsort(-total.astype(float))[:1200]]
query=query[query[:,genes].X.sum(1).A1>=100].copy()
Q=query[:,genes].to_df()
R=reference[:,genes].to_df()
print(Q.shape,R.shape,len(test))
```

```text
(742, 1200) (16000, 1200) 31
```

## Explore the tissue

The rectangle identifies a local tissue field. The background comes from the supplied alignment image.

```python
a=np.asarray(Image.open(gzip.open(image_file)).convert('RGB'))
def tissue(ax):
    ax.imshow(a)
    ax.set(xlim=(x,u),ylim=(w,y))
    ax.axis('off')
fig,axes=plt.subplots(1,2,figsize=(11,5),layout='constrained')
axes[0].imshow(a)
axes[0].set(xlim=(850,3850),ylim=(3900,780),title='P26 · breast tissue')
axes[0].add_patch(Rectangle((x,y),u-x,w-y,ec='#e96521',lw=2,fill=False))
axes[0].axis('off')
tissue(axes[1])
axes[1].set_title('Visium · selected field')
plt.show()
```

![Quick start with Visium, figure 1](_static/visium-figure-1.png)

## Run mapping

Standardize RNA separately within each assay. Fit a shared PCA and use cosine similarity for the SpatialMapKit assignment. Six distinct contributors per spot is a modeling choice.

```python
from sklearn.preprocessing import normalize
from sklearn.decomposition import PCA
from threadpoolctl import threadpool_limits
def standardized(frame):
    z=np.log1p(1e4*normalize(frame.to_numpy(dtype=float),norm='l1'))
    return np.clip((z-z.mean(0))/np.maximum(z.std(0),.2),-4,4)

with threadpool_limits(limits=4):
    model=PCA(n_components=30,random_state=50)
    embedding=model.fit_transform(np.vstack([standardized(Q),standardized(R)]))
    scores,support=smk.methods.correlation_scores(embedding[:len(Q)],embedding[len(Q):],metric='cosine')
capacity=6
solution=smk.assign_spots(scores,support,Q.index,R.index,np.full(len(Q),capacity),capacity_source='user')
links=pd.DataFrame(solution.as_dict()['assignments'])
assert links.reference_id.is_unique and links.groupby('spatial_id').size().eq(capacity).all()
print(len(links))
```

```text
4452
```

## Transfer features

Sum the withheld RNA counts of the reference cells assigned to each spot. Use VIM, EPCAM and KRT5 as examples selected during exploratory analysis.

```python
assay=reference[:,test].to_df()
pred=assay.loc[links.reference_id].groupby(links.spatial_id.to_numpy()).sum().loc[Q.index]
obs=query[:,test].to_df().loc[Q.index]
obs.columns=pred.columns=symbols.loc[test].to_numpy()
markers = ['VIM', 'EPCAM', 'KRT5']
assert set(markers).issubset(obs.columns) and obs.index.equals(pred.index)
```

## Visualize the results

Plot measured and predicted RNA on the tissue image. Scale each panel by its own 99th percentile after log transformation.

```python
def overlay(ax,frame,g,norm):
 co=xy.loc[frame.index].values
 r=scale["spot_diameter_fullres"]*scale["regist_target_img_scalef"]/2
 from matplotlib.collections import EllipseCollection
 v=frame[g].values
 colors=amber(norm(v));colors[:,3]=np.clip(np.where(v>0,.95,0),0,.95)
 ax.add_collection(EllipseCollection(2*r,2*r,0,units='xy',offsets=co,transOffset=ax.transData,facecolors=colors,linewidths=0))

fig,axes=plt.subplots(2,3,figsize=(12,8.3),layout='constrained')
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

![Quick start with Visium, figure 2](_static/visium-figure-2.png)
