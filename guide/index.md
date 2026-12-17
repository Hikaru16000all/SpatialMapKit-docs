# SpatialMapKit

Map single-cell RNA profiles to tissue locations. Trace each assignment to its source cell, transfer linked measurements and compare methods on held-out observations.

![Coronal brain section with measured Hpca and Mbp RNA on registered capture sites](_static/brain.png)

**Mouse brain · Visium**
The curved bands of *Hpca* signal follow the hippocampal formation. *Mbp* highlights a different arc above it. The same tissue image sits beneath both measurements. [Explore the section](slice.md).

## Paired measurements in tissue

::::{grid} 1 1 2 2
:gutter: 3

:::{grid-item-card} Protein · Kidney tumor
:link: protein
:link-type: doc
:img-top: _static/renal-dapi.png

Trace CD45, CD68 and HLA-DR across the same DAPI field.
:::

:::{grid-item-card} ATAC · Embryonic mouse brain
:link: atac
:link-type: doc
:img-top: _static/misar.png

Compare three gene activity maps on the original H&E section.
:::
::::

## Documentation

::::{grid} 1 1 2 2
:gutter: 3

:::{grid-item-card} Get started
:link: install
:link-type: doc

Set up Python and check your installation.
:::

:::{grid-item-card} User guide
:link: guide
:link-type: doc

Choose a spatial unit and prepare two AnnData objects.
:::

:::{grid-item-card} Tutorials
:link: tutorials
:link-type: doc

Explore tissue sections, paired measurements and benchmarks.
:::

:::{grid-item-card} API reference
:link: reference
:link-type: doc

Find parameters and return values by module.
:::
::::


```{toctree}
:hidden:

install
guide
tutorials
reference
```
