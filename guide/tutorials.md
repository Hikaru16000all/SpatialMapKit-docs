# Tutorials

Start with a small kidney tumor field or select a tissue and platform. Each guide links to the original data where applicable.

## Tissue atlas

::::{grid} 1 1 2 2
:gutter: 3

:::{grid-item-card} Mouse brain · Visium
:link: heldout
:link-type: doc
:img-top: _static/brain-compare.png

Trace the hippocampal arc across measured and reconstructed RNA.
:::

:::{grid-item-card} Kidney tumor · Xenium
:link: protein
:link-type: doc
:img-top: _static/protein_real-0.png

Find the sampled region and follow the same cell outlines through protein transfer.
:::

:::{grid-item-card} Colon · Visium HD
:link: hd
:link-type: doc
:img-top: _static/colon.png

Locate the selected bins in the registered tissue frame.
:::

:::{grid-item-card} Thymus · Stereo-seq
:link: stereo
:link-type: doc
:img-top: _static/thymus.png

Go from the entire segmented section to 500 cells.
:::

::::

## Mapping and reconstruction

::::{grid} 1 1 2 2
:gutter: 3

:::{grid-item-card} A first map
:link: quick
:link-type: doc

Trace a transferred antibody count to its source cell.
:::

:::{grid-item-card} Anatomy of a Visium section
:link: slice
:link-type: doc

Locate the hippocampal formation on a coronal section.
:::

:::{grid-item-card} Mapping a section
:link: visium
:link-type: doc

Reconstruct tissue RNA with two source cells per spot.
:::

:::{grid-item-card} Hold out a gene panel
:link: heldout
:link-type: doc

Compare predicted and measured patterns in the same tissue.
:::
::::

## Paired measurements

::::{grid} 1 1 2 2
:gutter: 3

:::{grid-item-card} Protein in renal carcinoma
:link: protein
:link-type: doc
:img-top: _static/renal-dapi.png

Compare three antibodies inside measured cell boundaries.
:::

:::{grid-item-card} Chromatin in embryonic brain
:link: atac
:link-type: doc
:img-top: _static/misar.png

Compare measured and transferred ATAC gene activity on MISAR-seq histology.
:::
::::

## Platform workflows

::::{grid} 1 1 2 2
:gutter: 3

:::{grid-item-card} Visium HD
:link: hd
:link-type: doc

Locate an 8 µm grid on a colorectal tissue image.
:::

:::{grid-item-card} Xenium
:link: xenium
:link-type: doc

Place a cell neighborhood in the context of a kidney tumor section.
:::

:::{grid-item-card} Stereo-seq
:link: stereo
:link-type: doc

Map a local CellBin region in mouse thymus.
:::

:::{grid-item-card} CosMx
:link: cosmx
:link-type: doc
:img-top: _static/cosmx_real-1.png

Separate fields of view in a lung tumor.
:::

:::{grid-item-card} MERFISH
:link: merfish
:link-type: doc
:img-top: _static/merfish_real-0.png

Compare neural populations in mouse visual cortex.
:::
::::

## Method benchmarking

::::{grid} 1 1 2 2
:gutter: 3

:::{grid-item-card} Three data tracks
:link: benchmark
:link-type: doc

Choose inputs and metrics for each experiment.
:::

:::{grid-item-card} Two methods on one split
:link: comparison
:link-type: doc

Compare RNA recovery on an identical set of locations.
:::

:::{grid-item-card} Add a method
:link: developer
:link-type: doc

Connect a score matrix to a common decoder.
:::
::::

```{toctree}
:hidden:

A first map <quick>
Anatomy of a Visium section <slice>
Mapping a section <visium>
Hold out a gene panel <heldout>
Protein in renal carcinoma <protein>
Chromatin in embryonic brain <atac>
Visium HD <hd>
Xenium <xenium>
Stereo-seq <stereo>
CosMx <cosmx>
MERFISH <merfish>
Three data tracks <benchmark>
Two methods on one split <comparison>
Add a method <developer>
```
