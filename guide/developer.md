# Add a method

An adapter receives a prepared problem. This example computes cosine scores on raw counts. The shared decoder converts the matrix into assignments.

```python
import spatialmapkit as smk
from scipy.spatial.distance import cdist

def raw_cosine(problem):
    query = problem.spatial[:, problem.features].X
    reference = problem.reference[:, problem.features].X
    def dense(x):
        return x.toarray() if hasattr(x, "toarray") else x
    return 1 - cdist(dense(query), dense(reference), metric="cosine")

smk.methods.register("raw_cosine", adapter=raw_cosine, version="1",
                     tasks=["cell_unique"], output="score_graph")
kidney = smk.bench.case("single_res/xenium@1")
runs = smk.bench.Benchmark([kidney], ["raw_cosine", "cosine"], ["rna.pearson"]).run()
print(runs.evaluate().table())
```

Keep spatial units in rows and reference cells in columns. The dense adapter is for small examples. It has access only to mapping inputs in the experiment. Register each name once per session.

For predictions computed elsewhere, use `smk.bench.evaluate` with an indexed table. A composition table supports composition scores but provides no individual source identities.

## Check a custom adapter in tissue

Use the [small renal field](quick.md). Compare a raw cosine adapter with the default log-transformed cosine method. Keep antibodies out of both fits.

```python
from scipy.spatial.distance import cdist

def raw_cosine(prepared):
    x = prepared.spatial[:, prepared.features].X
    y = prepared.reference[:, prepared.features].X
    return 1 - cdist(x, y, metric="cosine")

smk.methods.register("tutorial_cosine", adapter=raw_cosine, version="1",
                     tasks=["cell_unique"], output="score_graph")
import anndata as ad
query = ad.AnnData(Q)
query.obsm["spatial"] = xy.to_numpy()
raw = smk.Mapping(ad.AnnData(R), query, task="cell_unique").prepare(transform=None)
native = raw.solve(method="tutorial_cosine").assignments
display(native.head())
ref = ad.AnnData(R)
st = query
m = smk.Mapping(ref, st, task="cell_unique").prepare().solve("cosine").assignments.set_index("spatial_id")
case = smk.bench.case(reference=ref, spatial=st, task="cell_unique",
                      truth={"protein": truth.loc[Q.index, markers]}, name="kidney")
predictions = {}
for label, frame in [("Raw cosine", native.set_index("spatial_id")), ("log1p cosine", m)]:
    prediction = assay.loc[frame.loc[Q.index, "reference_id"], markers].copy()
    prediction.index = Q.index
    predictions[label] = prediction
scores = smk.bench.evaluate(case=case, predictions=predictions, kind="protein",
                            metrics=["protein.spearman", "protein.pearson"])
display(scores.table())
```

![Measured protein and built-in log cosine transfer on renal DAPI](_static/developer_real-1.png)

The lower row uses the built-in method. The comparison table evaluates both adapters on the same cell IDs.
