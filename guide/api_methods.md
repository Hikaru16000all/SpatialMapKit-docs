# Developer API

See [Choosing a mapping method](mapping_methods.md) for capacity-based mapping and the 21 isolated native runners. Use `smk.methods.list(task="native")` for their IDs. Availability in the catalog does not check installed dependencies.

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
