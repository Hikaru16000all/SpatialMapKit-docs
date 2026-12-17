# Developer API

```{py:function} spatialmapkit.methods.list(task=None)
Discover methods by task and check interactive availability.
```

```{py:function} spatialmapkit.methods.info(name)
Retrieve the eligibility and version of a named method.
```

```{py:function} spatialmapkit.methods.spec(name, params=None)
Bind a method to explicit parameters.
```

```{py:function} spatialmapkit.methods.register(name, *, adapter, version, tasks, output='score_graph')
Register a session-local adapter that returns a score graph, assignments or a composition table.
```
