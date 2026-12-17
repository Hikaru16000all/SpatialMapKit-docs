# A first map

Start with 80 cells and 400 distinct reference cells from the [renal carcinoma example](protein.md). Download the original Xenium export and separate the RNA and antibody panels before fitting.

![Original DAPI section and small query region](_static/quick_real-0.png)

```python
import anndata as ad

ref = ad.AnnData(R)
st = ad.AnnData(Q)
st.obsm["spatial"] = xy.to_numpy()
problem = smk.Mapping(ref, st, task="cell_unique")
prepared = problem.prepare(features="shared")
result = prepared.solve(method="cosine")
m = result.assignments.set_index("spatial_id").loc[Q.index]
assert m.reference_id.is_unique and m.reference_id.isin(R.index).all()
assert len(m) == len(Q)

pred = result.transfer(assay.loc[R.index, markers], reduce="mean").to_df().loc[Q.index, markers]
np.testing.assert_allclose(pred, assay.loc[m.reference_id, markers], atol=1e-6)
obs = truth.loc[Q.index, markers]
print(pred.corrwith(obs, method="spearman"))
cell = Q.index[0]
ref = m.loc[cell,"reference_id"]
print("query",cell,"reference",ref)
display(pd.DataFrame({"query":obs.loc[cell],"predicted":pred.loc[cell],"source":assay.loc[ref]}))
```

![Antibody counts and their matched sources on DAPI](_static/quick_real-1.png)

## Optional offline simulation

Generate 32 pseudo-spots with two contributors each. The generator retains the source identities for evaluation.

```python
import spatialmapkit as smk

ds = smk.datasets.simulate(seed=17, n_spots=32, cells_per_spot=2)
prepared = smk.Mapping(ds.reference, ds.spatial, ds.task).prepare(
    layer="counts", capacity=ds.capacity
)
run = prepared.solve("cosine")
a = run.assignments
assert a.reference_id.is_unique
assert a.groupby("spatial_id").size().eq(2).all()
print(a.head())
print(run.composition().to_df().head())
```

To vary the noise without changing the assignment rule, change the depth scale in `simulate`. Generate the case once and share it across the methods. [Choose a metric](benchmark.md).
