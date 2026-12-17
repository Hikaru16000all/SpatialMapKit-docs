# Visium HD in colorectal tissue

![Registered tissue and original acquisition frame](_static/colon.png)

The tiny outlined area on the left marks the central field. The right panel shows the original slide and its fiducials in acquisition orientation. The coordinate systems differ. Apply the bin coordinates only to the registered image.

## Download the section and reference

Use the P1CRC filtered matrix, tissue positions, spatial scale factors and images from [GSM8594567](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8594567). Obtain the corresponding Flex matrix from [GSM8594537](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8594537). Decompress the parquet and JSON files. Use the provider's 8 µm bins as spatial units.

## Register the selected bins

```python
import spatialmapkit as smk
import numpy as np
import json
from pathlib import Path

bins = smk.io.read_visium_hd("hd_crc.h5", "tissue_positions.parquet")
xy = bins.obsm["spatial"]
q = np.argsort(np.linalg.norm(xy - np.median(xy, axis=0), axis=1))[:512]
factor = json.loads(Path("scalefactors_json.json").read_text())["tissue_lowres_scalef"]
pixels = xy[q] * factor
```

## Map a local field

```python
import scanpy as sc
ref = sc.read_10x_h5("flex.h5")
ref = ref[:, ~ref.var_names.duplicated(False)]
r = np.random.default_rng(50).choice(ref.n_obs, 1800, replace=False)
reference = ref[r].copy()
panel = reference.var_names.intersection(bins.var_names)
total = np.asarray(reference[:, panel].X.sum(0)).ravel()
panel = panel[np.argsort(-total.astype(float))[:800]]
query = bins[q, panel].copy()
query = query[np.asarray(query.X.sum(1)).ravel() > 0].copy()
run = smk.Mapping(reference[:, panel], query).prepare().solve("cosine")
print(run.assignments.head())
```

The example retains 467 of 512 bins with usable signal. It chooses a single source profile per retained bin. A bin can include parts of multiple cells. The assignment does not establish segmentation.
