# Two methods on one split

Choose a fixed set of spatial RNA targets. Each method sees the same remaining genes, tissue locations and capacity vector.

```python
import spatialmapkit as smk
case = smk.bench.case("real_visium/coronal@1", split="genes_fold1")
assert not case.truth["rna"].columns.isin(case.spatial.var_names).any()
runs = smk.bench.Benchmark(
    [case], ["cosine", "pearson"], ["rna.pearson", "rna.spearman"]
).run()
scores = runs.evaluate()
print(scores.table())
print(smk.bench.compare(scores, metric="rna.spearman", support="paired"))
print(runs.evaluate(metrics=["coverage.spatial"]).table())
```

The ordering changes between Pearson and Spearman correlation in [this example](benchmark.md). Choose the primary metric before comparing results. Additional metrics can reuse the assignment. Changing the held-out panel requires a new map.

## Locate the evaluation field

![Coronal section and registered query field](_static/heldout_rna_evaluation-1.png)

The small teaching example uses 160 spots. For spatial comparisons across the hippocampus and cortex, see the [whole-section analysis](heldout.md).
