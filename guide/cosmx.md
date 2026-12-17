# CosMx fields in lymphoma

Use the F1_6 metadata and expression files from [GSE289194](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE289194). The table spans 58 fields. Cell IDs repeat across fields, so pair each identifier with its field number before selecting cells.

## Separate the query field

```python
import pandas as pd
import spatialmapkit as smk
from anndata import AnnData

keys = ["fov", "cell_ID"]
meta = pd.read_csv("GSE289194_F1_6_metadata_file.csv.gz")
meta = meta[meta.cell_ID > 0].set_index(keys, verify_integrity=True)
fields = meta.index.get_level_values(0)
query = meta[fields == fields.min()].sample(450, random_state=50)
ref = meta[fields != fields.min()].sample(1500, random_state=50)
selected = query.index.union(ref.index)
chunks = pd.read_csv("GSE289194_F1_6_exprMat_file.csv.gz", chunksize=1000)
parts = []
for chunk in chunks:
    chunk = chunk.set_index(keys)
    parts.append(chunk[chunk.index.isin(selected)])
x = pd.concat(parts, verify_integrity=True)
x = x.loc[:, ~x.columns.str.match("^(NegPrb|Negative|SystemControl|FalseCode|Blank)", case=False)]
panel = x.loc[ref.index].sum().nlargest(700).index
```

## Preserve one coordinate system

```python
def to_data(frame):
    values = x.loc[frame.index, panel].copy()
    values.index = [f"{field}_{cell}" for field, cell in frame.index]
    return AnnData(values)

st, reference = to_data(query), to_data(ref)
st.obsm["spatial"] = query[["CenterX_local_px", "CenterY_local_px"]].to_numpy()
keep = (st.X.sum(0) > 0) & (reference.X.sum(0) > 0)
st, reference = st[:, keep].copy(), reference[:, keep].copy()
reference = reference[reference.X.sum(1) > 0].copy()
st = st[st.X.sum(1) > 0].copy()
run = smk.Mapping(reference, st).prepare().solve()
print(run.assignments.head())
```

The fields have separate local origins. For a tissue overview, request the matching morphology mosaic and register it with global coordinates. The local x and y columns alone cannot reconstruct that image.
