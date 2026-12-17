# SpatialMapKit

SpatialMapKit is a Python library for **single-cell to spatial mapping** and **paired feature transfer**. It uses shared RNA measurements to match reference cells to tissue spots or segmented cells.

<picture class="mapping-overview">
  <source media="(max-width: 680px)" srcset="_static/workflow-small.svg">
  <img src="_static/workflow.svg" alt="Reference cells and spatial locations share RNA genes. Matching these profiles places cells in tissue and transfers paired measurements." />
</picture>

## Key applications

These schematic maps show the same tissue locations. Each column has its own color scale.

:::::{grid} 1 1 2 2
:gutter: 3

::::{grid-item-card} Map cells to tissue
:link: visium
:link-type: doc
:img-top: _static/map-axes.svg

Estimate the fraction of each cell type among the reference cells assigned to a spot.

:::{card-footer}
Explore Visium →
:::
::::

::::{grid-item-card} Transfer paired features
:link: protein
:link-type: doc
:img-top: _static/transfer-axes.svg

Use the RNA map to predict the relative abundance of each protein from paired antibody counts.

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
