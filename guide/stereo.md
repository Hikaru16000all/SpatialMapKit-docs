# A local Stereo-seq thymus region

![Full mouse thymus cell segmentation and the local field](_static/thymus.png)

The left panel renders all 208,334 CellBin outlines. The red box locates the region shown on the right. Its rounded edge comes from the distance-based sample selection. Color shows total measured RNA counts within each selected cell. White gaps have no selected polygon. Both panels use the original cell boundaries.

Download the [A02677B5 mouse thymus CellBin file](https://demo.stomicsdb.tech/A02677B5_Mouse_Thymus_Stereo-CITE_FF_V1.0_DAPI/outs/A02677B5.cellbin.gef) from [STOmics](https://en.stomics.tech/col1301/index). The example uses 500 segmented cells near the center. The reference contains 1,600 cells outside this region with a gap of 100 coordinate units.

## Extract the cells

```python
import h5py
import numpy as np
import pandas as pd
import spatialmapkit as smk
from anndata import AnnData
from scipy.sparse import csr_matrix

with h5py.File("A02677B5.cellbin.gef") as handle:
    group = handle["cellBin"]
    cells = group["cell"][:]
    genes = pd.Index(group["gene"][:]["geneName"].astype(str))
    xy = np.column_stack([cells["x"], cells["y"]]).astype(float)
    distance = np.linalg.norm(xy - np.median(xy, axis=0), axis=1)
    ok = cells["geneCount"] >= 40
    q = np.argsort(np.where(ok, distance, np.inf))[:500]
    pool = np.flatnonzero(ok & (distance > distance[q].max() + 100))
    r = np.random.default_rng(50).choice(pool, 1600, replace=False)
    rows = np.r_[q, r]
    entries = group["cellExp"]
    records = []
    for row in rows:
        start = int(cells["offset"][row])
        records.append(entries[start:start + int(cells["geneCount"][row])])
```

## Check counts and map

```python
records = np.concatenate(records)
ptr = np.r_[0, np.cumsum(cells["geneCount"][rows], dtype=np.int64)]
X = csr_matrix((records["count"], records["geneID"], ptr),
               shape=(len(rows), len(genes)))
np.testing.assert_array_equal(X.sum(axis=1).A1, cells["expCount"][rows])
panel = np.flatnonzero(~genes.duplicated(False) & (genes != ""))
panel = panel[np.argsort(-X[len(q):, panel].sum(0).A1.astype(float))[:900]]
adata = AnnData(X[:, panel], obs=pd.DataFrame(index=cells["id"][rows].astype(str)),
                var=pd.DataFrame(index=genes[panel]))
adata.obsm["spatial"] = xy[rows]
st, ref = adata[:len(q)], adata[len(q):]
keep = (st.X.sum(0).A1 > 0) & (ref.X.sum(0).A1 > 0)
run = smk.Mapping(ref[:, keep], st[:, keep]).prepare().solve()
print(run.assignments.shape)
```

This design tests a local assignment. A whole-organ image requires the aligned source stain or the complete set of recorded cell boundaries.

## Recover the boundary coordinates

The GEF stores vertices relative to each cell center and pads the arrays with a sentinel. Apply the offsets in the original coordinate frame. The code below draws the actual polygons and keeps the selected cells in the same order as their counts.

```python
from matplotlib.collections import PolyCollection
import matplotlib.pyplot as plt

with h5py.File("A02677B5.cellbin.gef") as handle:
    borders = handle["cellBin/cellBorder"][:]
shapes = []
for i in q:
    offsets = borders[i]
    shapes.append(offsets[offsets[:, 0] != 32767] + xy[i])
fig, ax = plt.subplots(figsize=(6, 6))
patches = PolyCollection(shapes, array=cells["expCount"][q], cmap="BuGn",
                         edgecolors="grey", linewidths=0.2)
ax.add_collection(patches)
ax.autoscale_view()
ax.set_aspect("equal")
ax.invert_yaxis()
ax.set_axis_off()
fig.colorbar(patches, ax=ax, label="RNA counts")
plt.show()
```
