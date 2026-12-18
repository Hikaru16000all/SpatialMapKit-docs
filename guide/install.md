# Installation

Use the current private source tree (0.3.1.dev0) for the tutorials.

From the project root, create a Python 3.13 environment and activate it before installing the package.

```bash
python -m venv .venv
# Linux or macOS
source .venv/bin/activate
# Windows PowerShell users can instead run .venv\Scripts\Activate.ps1
python -m pip install -e ".[notebooks,cellpose-sam]"
python -c "import spatialmapkit as smk; print(smk.datasets.list())"
```

Visium HD uses Bin2cell 0.3.5 to aggregate 2 µm bins by published cell membership. Allow several GB of free space for temporary Parquet files.

Use the same environment for your Jupyter kernel. Set SMK_RAW and SPATIALMAPKIT_DATA to a writable directory to reuse downloads. Install curl for range requests. The ATAC example also needs Rscript with Matrix and SeuratObject. Follow the original providers' data terms.

[Quick start with Visium](quick.md).

## Optional Visium environments

Use Python 3.11 for isolated model environments. Set `SMK_CYTOSPACE_PYTHON` to the interpreter with [CytoSPACE 1.1.0](https://github.com/digitalcytometry/CytoSPACE/tree/6dfc9bd37d8c52697d86d4affd144a427619c81a), NumPy below 2, pandas 2.1–2.2, datatable, Scanpy and OR-Tools 9.10.4067. Put Rscript with Seurat and dplyr on PATH for fraction estimation.

Set `SMK_TANGRAM_REFINEMENT_PYTHON` to a refined-tangram 0.1.0 interpreter. For segmentation, install the stardist or cellpose extra, or set `SMK_SEGMENTATION_PYTHON` to an environment with the selected model. First use may download weights. The Visium notebook also uses tifffile, scikit-image and scikit-learn.

The `pathology` extra installs PyTorch, OpenCV and scikit-image. For a separate inference environment, install this extra there and set `SMK_SEGMENTATION_PYTHON` to its Python executable. The mouse brain Visium tutorial uses Cellpose-SAM 4.2.1 with `cpsam_v2`. The notebooks extra includes Scanpy and umap-learn for the reference embedding. The Visium tutorial also downloads the Allen annotation table (1.39 GB). Allow at least 17 GB of disk space for the full-resolution fluorescence image, the Allen HPF matrix, model weights and derived caches. Set `SMK_RAW` to a dedicated cache folder. To use CellViT-256 or HoVer-Net on H&E, install the optional `pathology` extra. See [preprocessing](api_pp.md) for model sources.
