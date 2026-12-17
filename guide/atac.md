# Chromatin activity in melanoma

## Start from matched nuclei

Obtain the RNA matrix, peak matrix and spatial embedding from [the eSpatial Slide-tags data](https://github.com/xmuhuanglab/eSpatial/tree/2b481448c5ad733387baa36d0fbc5ebc3fb24a91/Data/). The example uses the original nucleus IDs. The supplied embedding contains positions. A histology image registered to these coordinates was unavailable, so this page reports a biological contrast without drawing invented tissue boundaries.

```r
library(Matrix)
library(SeuratObject)
rna <- readRDS("exp.mat.rds")
peaks <- readRDS("cre.mat.rds")
xy <- Embeddings(readRDS("cells.coordinates.rds"))
ids <- colnames(rna)
stopifnot(!anyDuplicated(ids), setequal(ids, colnames(peaks)), setequal(ids, rownames(xy)))
writeMM(rna, "rna.mtx")
writeMM(peaks[, ids], "peaks.mtx")
write.csv(xy[ids, ], "xy.csv")
writeLines(rownames(rna), "genes.txt")
writeLines(rownames(peaks), "peaks.txt")
```

## Define gene activity

For each gene, select the longest NM transcript from [hg38 refGene](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/refGene.txt.gz). Count peaks whose midpoint is inside the transcript span extended by 2 kb upstream on the correct strand. Divide counts by total peak depth and multiply by 10,000. Use the same rule for both sides. A gene activity score is a proxy derived from accessibility.

```python
import spatialmapkit as smk
import numpy as np
import pandas as pd
from scipy.io import mmread
from anndata import AnnData
from scipy.sparse import csr_matrix

xy = pd.read_csv("xy.csv", index_col=0)
X = mmread("rna.mtx").T.tocsr()
A = mmread("peaks.mtx").T.tocsr()
genes = pd.Index(open("genes.txt").read().splitlines())
regions = pd.Series(open("peaks.txt").read().splitlines()).str.rsplit("-", n=2, expand=True)
mid = (regions[1].astype(int) + regions[2].astype(int)) // 2
anno = pd.read_csv("refGene.txt.gz", sep="\t", header=None, low_memory=False)
depth = A.sum(1).A1
scores = {}
for gene in ["MITF", "SOX10"]:
    rows = anno[(anno[12] == gene) & anno[1].str.startswith("NM_")]
    tx = rows.loc[(rows[5] - rows[4]).idxmax()]
    start = tx[4] - 2000 * (tx[3] == "+")
    end = tx[5] + 2000 * (tx[3] == "-")
    mask = regions[0].eq(tx[2]) & mid.ge(start) & mid.lt(end)
    scores[gene] = A[:, mask.to_numpy()].sum(1).A1 * 1e4 / np.where(depth > 0, depth, np.nan)
activity = pd.DataFrame(scores, index=xy.index)
```

## Transfer through RNA

```python
rows = np.random.default_rng(50).permutation(np.flatnonzero((depth > 0) & (X.sum(1).A1 > 0)))
q, r = rows[:len(rows)//3], rows[len(rows)//3:]
panel = np.argsort(-X[r].sum(0).A1.astype(float))[:1200]
data = AnnData(csr_matrix(X[:, panel]), obs=pd.DataFrame(index=xy.index),
               var=pd.DataFrame(index=genes[panel]))
data.obsm["spatial"] = xy.to_numpy()
query = data[q].copy()
ref = data[r].copy()
panel = (query.X.sum(0).A1 > 0) & (ref.X.sum(0).A1 > 0)
run = smk.Mapping(ref[:, panel], query[:, panel]).prepare().solve()
pred = run.transfer(activity.iloc[r]).to_df()
meas = activity.iloc[q]
positive = query[:, ["MLANA", "PMEL"]].X.sum(1).A1 > 0
print(meas.gt(0).groupby(positive).mean())
print(pred.gt(0).groupby(positive).mean())
```

## A marker-defined contrast

Among 664 query nuclei, 456 had detectable PMEL or MLANA RNA. The table reports the percentage with nonzero ATAC-derived activity.

| Gene | Measured, RNA positive | Transferred, RNA positive | Measured, RNA negative | Transferred, RNA negative |
|---|---:|---:|---:|---:|
| SOX10 | 24.1% | 32.0% | 0.5% | 2.4% |
| MITF | 27.4% | 32.0% | 2.4% | 1.9% |

These groups use RNA that also contributed to mapping. They describe the selected sample and do not independently validate cell identity or establish tissue anatomy.
