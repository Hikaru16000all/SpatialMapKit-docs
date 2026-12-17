# Protein transfer in renal carcinoma

![Whole tissue and location of the selected cells](_static/renal-section.png)

## Compare the same boundaries

![Measured and transferred CD45, CD68 and HLA-DR in vendor cell polygons](_static/kidney.png)

The cell outlines stay fixed across rows. In the upper part of the field, the high CD45 signal spans several neighboring cells. CD68 is more restricted. The maps preserve isolated cells and gaps. Each column shares one log-count scale across rows. The bars mark 50 µm.

[Human kidney cancer, Xenium RNA and protein](https://www.10xgenomics.com/datasets/xenium-protein-ffpe-human-renal-carcinoma) · 10x Genomics, CC BY 4.0. The figures render vendor cell polygons and assay values.

## Transfer reference measurements

Continue from [the Xenium field](xenium.md). Read protein features separately. Only reference rows enter the transfer. Query measurements provide the independent comparison.

```python
import h5py
from scipy.sparse import csr_matrix

with h5py.File("cell_feature_matrix.h5") as handle:
    g = handle["matrix"]
    counts = csr_matrix((g["data"][:], g["indices"][:], g["indptr"][:]),
                        shape=tuple(g["shape"][:][::-1]))
    keep = g["features/feature_type"][:].astype(str) == "Protein Expression"
    proteins = pd.DataFrame(counts[:, keep].toarray(),
                            index=g["barcodes"][:].astype(str),
                            columns=g["features/name"][:].astype(str)[keep])
markers = ["CD45", "CD68", "HLA-DR"]
pred = run.transfer(proteins.loc[reference.obs_names, markers]).to_df()
meas = proteins.loc[query.obs_names, markers]
print(pred.corrwith(meas, method="spearman"))
```

## Render the tissue

```python
from matplotlib.collections import PolyCollection
import matplotlib.pyplot as plt

fig, axes = plt.subplots(2, 3, figsize=(12, 8), layout="constrained")
for j, gene in enumerate(markers):
    limit = np.log1p(max(meas[gene].max(), pred[gene].max()))
    for ax, frame in zip(axes[:, j], [meas, pred]):
        values = np.log1p(frame.loc[query.obs_names, gene].to_numpy())
        cells = PolyCollection(polygons, array=values, cmap="BuGn",
                               edgecolors="grey", linewidths=0.15)
        cells.set_clim(0, limit)
        ax.add_collection(cells)
        ax.autoscale_view()
        ax.set_aspect("equal")
        ax.invert_yaxis()
        ax.set_axis_off()
    axes[0, j].set_title(gene)
    fig.colorbar(cells, ax=axes[:, j], orientation="horizontal")
plt.show()
```

These are selected markers from a within-section transfer. Their measured versus transferred Spearman correlations were 0.73 for CD45, 0.72 for CD68 and 0.70 for HLA-DR. No smoothing was applied.
