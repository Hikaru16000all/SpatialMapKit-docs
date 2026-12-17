# A first map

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
