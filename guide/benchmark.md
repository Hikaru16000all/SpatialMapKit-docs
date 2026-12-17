# Three data tracks

![Visium benchmark field on the mouse brain section](_static/benchmark_tracks-0.png)

The Visium track uses this central field. The [single-cell track](xenium.md) uses the kidney tumor section.

Start with data that can answer your question. Known cell destinations support location accuracy. The two real tissue examples have held-out RNA and support expression recovery.

```python
import spatialmapkit as smk

print(smk.bench.datasets())
sim = smk.bench.case("simulated/pseudo_spots@1")
brain = smk.bench.case("real_visium/coronal@1")
kidney = smk.bench.case("single_res/xenium@1")
print(smk.bench.metrics(case=brain, include_unavailable=True))

experiment = smk.bench.Benchmark(
    cases=[sim, brain, kidney], methods=["cosine", "pearson"],
    metrics={
        sim.id: ["location.acc", "composition.ctca"],
        brain.id: ["rna.pearson", "rna.spearman"],
        kidney.id: ["rna.pearson", "rna.spearman"],
    }, seeds=[42]
)
plan = experiment.inspect()
print(plan.summary())
runs = plan.run()
scores = runs.evaluate()
print(scores.table())
```

## Example results

| Data | Metric | Cosine | Pearson | Valid / total |
|---|---|---:|---:|---:|
| Simulated | Location accuracy | 0.873 | 0.909 | 55 / 64 |
| Simulated | Composition CTCA | 0.828 | 0.828 | 32 / 32 |
| Visium | RNA Pearson | 0.297 | 0.310 | 50 / 50 |
| Visium | RNA Spearman | 0.359 | 0.279 | 50 / 50 |
| Xenium | RNA Pearson | 0.129 | 0.123 | 36 / 40 |
| Xenium | RNA Spearman | 0.138 | 0.130 | 36 / 40 |

These are small teaching cases. The Visium evaluation uses 160 spots. The Xenium case holds out cells within a section. Four targets lacked variation for correlation. The [full brain demonstration](heldout.md) uses a different reference sample and gene split.
