# SpatialMapKit

SpatialMapKit is a Python library for **single-cell to spatial mapping** and **paired feature transfer**. It uses shared RNA measurements to match reference cells to tissue spots or segmented cells.

<picture class="mapping-overview">
  <source media="(max-width: 620px)" srcset="_static/workflow-small.svg">
  <img src="_static/workflow.svg" alt="Single-cell and spatial RNA are matched using shared genes. Paired protein or ATAC measurements are linked by cell ID and transferred through the RNA map." />
</picture>

## Key applications

:::::{grid} 1 1 2 2
:gutter: 3

::::{grid-item-card} Map cells to tissue
:link: visium
:link-type: doc
:img-top: _static/home-visium.png

Assign multiple cells to each Visium spot or match individual segmented cells. Compare measured and reconstructed RNA for genes held out of mapping.

:::{card-footer}
Explore Visium →
:::
::::

::::{grid-item-card} Transfer paired features
:link: protein
:link-type: doc
:img-top: _static/home-protein.png

Use the RNA map to transfer measurements paired with reference cells, including antibody counts and ATAC-derived gene activity.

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
