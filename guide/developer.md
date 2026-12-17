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
