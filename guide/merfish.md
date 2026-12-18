# MERFISH in visual cortex

## Import packages

```python
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import spatialmapkit as smk
```

## Download the data

The [Allen VISp SpaceTx release](https://github.com/spacetx-spacejam/data) provides MERFISH single-cell RNA counts, cell coordinates and a stitched DAPI projection of mouse visual cortex.

Retrieve expression and imaging data from the same specimen.

```python
files = smk.datasets.merfish_visp()
```

## Load and preprocess

```python
table, field = smk.io.read_merfish_image(files.counts, files.image, size=(1956, 2150))
```

```python
pixels = smk.pp.register_dapi(
    table[["x_um", "y_um"]].to_numpy(), field, n_fit=1500,
    bounds=[(1.055, 1.145), (1.07, 1.15), (-8, 115), (-4, 130)],
)
```

```python
markers = ["Gad2", "Slc17a7"]
st, ref, q, assay = smk.pp.prepare_merfish(
    table, features=table.columns[2:table.columns.get_loc("area")],
    heldout=markers, n_query=799, seed=50,
)
print(st.shape, ref.shape)
```

```text
(799, 266) (1577, 266)
```

## Explore the tissue

```python
contrast = (0, np.percentile(field, 99.7))
smk.pl.tissue(field, contrast=contrast, titles=["VISp / DAPI"])
plt.show()
```

![MERFISH in visual cortex, figure 1](_static/merfish-figure-1.png)

## Run mapping

**Map reference cells to spatial locations**

```python
result = smk.Mapping(ref, st).prepare().solve(method="cosine")
```

## Transfer features

```python
measured = assay.loc[st.obs_names]
```

**Transfer features by reference cell ID**

```python
predicted = result.transfer_frame(assay)
```

## Visualize the results

```python
# Draw rings at positive cells in the registered DAPI field.
smk.pl.marker_overlay(measured, predicted, markers, xy=pixels[q], image=field,
                      contrast=contrast, colors=["#ffba39", "#33eabb"], title="VISp / DAPI")
plt.show()
```

![MERFISH in visual cortex, figure 2](_static/merfish-figure-2.png)
