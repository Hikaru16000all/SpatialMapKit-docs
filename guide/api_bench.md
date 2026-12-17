# Method benchmarking

```{py:class} spatialmapkit.bench.Benchmark(cases: list, methods: list, metrics: object = 'recommended', seeds: list = [42])
Choose cases, methods, metrics and solver seeds. The default seed list contains 42.
```

```{py:function} spatialmapkit.bench.datasets(track=None)
Filter the example catalog by experimental track.
```

```{py:function} spatialmapkit.bench.case(dataset=None, *, reference=None, spatial=None, task=None, truth=None, capacity=None, name=None, version='1', split=None, protocol=None, domain_model=None, label_key='cell_type')
Create a comparison unit with separate evaluation evidence. Supply the same split for every method.
```

```{py:function} spatialmapkit.bench.metrics(case=None, include_unavailable=False, family=None, direction=None)
Inspect metric names, evidence requirements, versions and directions.
```

```{py:method} spatialmapkit.bench.Benchmark.inspect()
Validate method and metric combinations before fitting.
```

```{py:method} spatialmapkit.bench.Benchmark.run(work_dir=None)
Run the experiment. A work directory preserves the plan and subsequent score exports.
```

```{py:method} spatialmapkit.bench.Runs.evaluate(metrics=None)
Reuse fitted maps to evaluate additional compatible metrics.
```

```{py:function} spatialmapkit.bench.evaluate(*, case, predictions, kind, metrics)
Score external predictions by aligned ID without fitting.
```

```{py:function} spatialmapkit.bench.compare(scores, *, metric, support='paired')
Compare on paired or complete-case support. Differences use left minus right.
```

```{py:method} spatialmapkit.bench.Scores.table()
Return long-form scores with denominators, status and failure reasons.
```

```{py:method} spatialmapkit.bench.Scores.write(path)
Create a CSV without replacing existing results.
```
