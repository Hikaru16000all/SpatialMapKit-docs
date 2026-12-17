# SpatialMapKit

SpatialMapKit is a Python library for **single-cell to spatial mapping** and **paired feature transfer**. It uses shared RNA measurements to match reference cells to tissue spots or segmented cells.

<picture class="mapping-overview">
  <source media="(max-width: 680px)" srcset="_static/workflow-small.svg">
  <img src="_static/workflow.svg" alt="Reference cells and spatial locations share RNA genes. Matching these profiles places cells in tissue and transfers paired measurements." />
</picture>

## Key applications

Both diagrams use *x* and *y* for tissue position. Height shows the quantity of interest in each example.

:::::{grid} 1 1 2 2
:gutter: 3

::::{grid-item-card} Map cells to tissue
:link: visium
:link-type: doc
:img-top: _static/map-axes.svg

Assign reference cells to spots or segmented cells. Here, color identifies the most common cell type at each spot.

:::{card-footer}
Explore Visium →
:::
::::

::::{grid-item-card} Transfer paired features
:link: protein
:link-type: doc
:img-top: _static/transfer-axes.svg

Use the same map to transfer antibody counts or ATAC-derived gene activity. Here, color tracks predicted abundance.

:::{card-footer}
Explore protein transfer →
:::
::::
:::::

## Getting started

[Install SpatialMapKit](install.md) from an authorized checkout. Then [run your first mapping](quick.md) and trace a predicted antibody count back to its source cell in a kidney tumor.

:::::{grid} 1 1 3 3
:gutter: 2

::::{grid-item-card} User guide
:link: guide
:link-type: doc

Choose the spatial unit and prepare your data.
::::

::::{grid-item-card} Tutorials
:link: tutorials
:link-type: doc

Follow nine examples with real tissue data.
::::

::::{grid-item-card} API reference
:link: reference
:link-type: doc

Find classes, functions and parameters.
::::
:::::

```{toctree}
:hidden:

install
guide
tutorials
reference
```
