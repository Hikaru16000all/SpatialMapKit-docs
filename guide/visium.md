# Mapping a mouse brain section

![The central 300 spots and measured Hpca and Mbp](_static/visium_real-0.png)

The cyan box marks the 300-spot field in the platform notebook.

The small tutorial case uses 160 central spots. The full-section example below keeps all 2,702 tissue spots and reserves 12 genes for independent evaluation.

[Adult Mouse Brain, Coronal](https://cf.10xgenomics.com/samples/spatial-exp/1.1.0/V1_Adult_Mouse_Brain/V1_Adult_Mouse_Brain_web_summary.html) · 10x Genomics, CC BY 4.0. Figures use the Space Ranger tissue image with registered overlays. The [GSE113576 reference](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE113576) comes from a separate mouse preoptic study.

## Start with the small experiment

```python
import spatialmapkit as smk
ds = smk.datasets.load("real_visium/coronal@1")
plan = smk.Mapping(ds.reference, ds.spatial, task=ds.task).prepare(
    layer="counts", capacity=ds.capacity
)
run = plan.solve("cosine")
print(run.assignments.groupby("spatial_id").size().value_counts())
```

## Prepare the full section

Read the original counts from the same download. Sample the reference once, keeping 8,500 cells. The example below loads a large sparse matrix into memory. On smaller machines, stream the Matrix Market entries in blocks and retain the same selected columns.

```python
import pandas as pd
import numpy as np
from scipy.io import mmread

files = smk.datasets.fetch("real_visium/coronal@1")
st = smk.io.read_visium(files["coronal.h5"], files["coronal.tar.gz"])
genes = pd.Index(pd.read_csv(files["GSE113576_genes.tsv.gz"], sep="\t", header=None)[1])
ids = pd.Index(pd.read_csv(files["GSE113576_barcodes.tsv.gz"], header=None)[0])
rows = np.sort(np.random.default_rng(50).choice(len(ids), 8500, replace=False))
matrix = mmread(files["GSE113576_matrix.mtx.gz"]).T.tocsr()[rows]
common = genes[~genes.duplicated(False)].intersection(st.var_names)
ref = pd.DataFrame.sparse.from_spmatrix(
    matrix[:, genes.get_indexer_for(common)], index=ids[rows], columns=common
)
held = "Mbp Gad1 Slc17a7 Hpca Prox1 Ttr Pcp4 Cux2 Plp1 Snap25 Rbfox3 Camk2a".split()
top = common[np.argsort(-np.asarray(matrix[:, genes.get_indexer_for(common)].sum(0)).ravel().astype(float))[:750]]
panel = top.difference(held, sort=False)
query = st[:, panel].to_df()
reference = ref[panel].sparse.to_dense()
panel = panel[(reference.sum() > 0) & (query.sum() > 0)]
xy = st.obsm["spatial"]
order = np.argsort(np.linalg.norm(xy - np.median(xy, axis=0), axis=1))
query = query.iloc[order][panel]
reference = reference[panel]
```

## Assign distinct contributors

The restricted candidate graph could not fill every slot. The full analysis used exact cosine scores over all reference cells and the same capacity of two at each spot. This requires substantially more memory than the small example.

```python
scores, support = smk.methods.correlation_scores(
    np.log1p(query.to_numpy()), np.log1p(reference.to_numpy()), metric="cosine"
)
solution = smk.assign_spots(
    scores, support, query.index, reference.index,
    np.full(len(query), 2), capacity_source="user"
)
links = pd.DataFrame(solution.as_dict()["assignments"])
assert links.reference_id.is_unique and len(links) == 5404
```

[Compare the measured and mapped tissue](heldout.md)
