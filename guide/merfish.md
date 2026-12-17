# MERFISH in the mouse preoptic region

Obtain the [Moffitt and Bambah-Mukku MERFISH cell table](https://doi.org/10.5061/dryad.8t8s248) and the [GSE113576 RNA reference](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE113576). Restrict the analysis to animal 12 and the plane at bregma 0.26. This preserves the tissue plane rather than pooling partially overlapping coordinates across sections.

## Choose the section

```python
import numpy as np
import pandas as pd
import spatialmapkit as smk
from anndata import AnnData

reader = pd.read_csv("Moffitt_and_Bambah-Mukku_et_al_merfish_all_cells.csv",
                     index_col="Cell_ID", chunksize=50000)
section = pd.concat([part[(part.Animal_ID == 12) & (part.Bregma == 0.26)]
                     for part in reader])
assert len(section) == 5787
print(section.Cell_class.value_counts().head())
sample = section.sample(600, random_state=50)
```

The source annotations include 1,989 inhibitory neurons and 858 cells in the OD Mature 2 group. Reserve these annotations for evaluation. Exclude blank probes and preserve the authors' expression units.

## Map the shared panel

```python
from scipy.io import mmread
files = smk.datasets.fetch("real_visium/coronal@1")
genes = pd.Index(pd.read_csv(files["GSE113576_genes.tsv.gz"], header=None, sep="\t")[1])
ids = pd.Index(pd.read_csv(files["GSE113576_barcodes.tsv.gz"], header=None)[0])
idx = np.sort(np.random.default_rng(50).choice(len(ids), 2400, replace=False))
panel = genes[~genes.duplicated(False)].intersection(sample.columns[8:])
panel = panel[~panel.str.startswith("Blank")]
matrix = mmread(files["GSE113576_matrix.mtx.gz"]).T.tocsr()
ref = AnnData(matrix[idx][:, genes.get_indexer_for(panel)],
              obs=pd.DataFrame(index=ids[idx]), var=pd.DataFrame(index=panel))
st = AnnData(sample[panel].copy())
st.obsm["spatial"] = sample[["Centroid_X", "Centroid_Y"]].to_numpy()
keep = (st.X.sum(0) > 0) & (ref.X.sum(0).A1 > 0)
run = smk.Mapping(ref[:, keep], st[:, keep]).prepare().solve()
print(run.assignments.head())
```

The loader supplies the same GEO reference used for the Visium example. Only the GEO files enter this analysis. The original cell table supplies centroids and annotations, without an aligned anatomical stain.
