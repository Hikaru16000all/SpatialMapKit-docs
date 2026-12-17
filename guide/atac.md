# Chromatin activity in embryonic mouse brain

Map MISAR-seq RNA from E18.5 section S1 to distinct grid units in S2. Then transfer only the ATAC signal paired with each reference unit. S1 peak counts are kept out of mapping. This is a cross-section demonstration, without an independent-animal claim.

[Study](https://www.nature.com/articles/s41592-023-01884-1) · [Data](https://www.biosino.org/node/project/detail/OEP003285) · [Coordinate convention](https://github.com/gpenglab/MISAR-seq) · [UCSC mm10](https://hgdownload.soe.ucsc.edu/goldenPath/mm10/database/)

![S1 measured and S2-transferred ATAC gene activity on the same S1 H&E](_static/misar.png)

**Top row · measured S1 activity. Bottom row · transferred activity.** Foxg1, Lhx2 and Emx1 share a broad regional signal. Agreement at individual sites is modest (Spearman 0.26, 0.22 and 0.16). The transferred maps miss many local peaks.

## Locate the capture sites

The two matrices reuse barcode strings. Prefix them by section before matching. Retain positions with at least 1,000 RNA counts and median green intensity below 185 inside the capture square. This teaching filter excludes pale background and differs from the published tissue mask. We use the native grid windows without interpolation.

![Original MISAR-seq tissue sections with capture regions](_static/atac_real-0.png)

## Fit on RNA alone

Select 2,000 abundant reference genes. Standardize log-normalized counts within each section, project to a common RNA basis, then compare the first 20 components by cosine similarity. The decoder enforces one distinct S2 source per S1 grid unit. Here `cell_unique` expresses the assignment constraint. Each observation is a multicellular capture site.

```python
from sklearn.preprocessing import normalize
from sklearn.decomposition import PCA
from threadpoolctl import threadpool_limits

def joint_pca(problem):
    def standardize(x):
        z = np.log1p(1e4 * normalize(x.astype(float), norm="l1").toarray())
        return np.clip((z - z.mean(0)) / np.maximum(z.std(0), .1), -5, 5)
    x = standardize(problem.spatial.X)
    y = standardize(problem.reference.X)
    with threadpool_limits(limits=4):
        scores = PCA(n_components=40, random_state=0).fit_transform(np.vstack([x, y]))
        scores = normalize(scores[:, :20])
        return scores[:len(x)] @ scores[len(x):].T

smk.methods.register("misar_rna_pca20", adapter=joint_pca, version="1",
                     tasks=["cell_unique"], output="score_graph")
common = reference.var_names.intersection(query.var_names)
counts = reference[:, common].X.sum(axis=0).A1
genes = common[np.argsort(-counts.astype(float))[:2000]]
problem = smk.Mapping(reference[:, genes].copy(), query[:, genes].copy(), task="cell_unique")
prepared = problem.prepare(layer=None)
run = prepared.solve(method="misar_rna_pca20")
assert run.assignments.reference_id.is_unique and len(run.assignments) == query.n_obs
print(prepared.summary())
```

## Transfer gene activity

Use the longest RefSeq NM transcript per gene plus 2 kb upstream. Sum peaks whose midpoint is inside that window and normalize by total peak counts per site. Require two or more peaks per gene in each section. Peak sets were called separately. These accessibility-derived values are not direct RNA measurements.

```python
reference_activity = activity(r_peaks, reference.obs_names, targets)
pred = run.transfer(reference_activity).to_df()
meas = activity(q_peaks, query.obs_names, targets)
shared = meas.columns.intersection(pred.columns)
meas, pred = meas[shared], pred.loc[meas.index, shared]
rho = pred.corrwith(meas, method="spearman")
print(rho.sort_values(ascending=False).head(12))
```

## Compare in the same tissue frame

Both rows use the original S1 H&E. Colors share a pooled 99th percentile cap per gene. Zero activity is transparent. No smoothing or interpolation is used. Targets and the RNA comparator were selected after exploratory review. The correlations quantify agreement across the retained grid units, not recovery of individual cells.
