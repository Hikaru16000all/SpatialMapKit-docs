# Installation

The documentation is public. Running these examples requires access to the development version of SpatialMapKit with the Mapping API. The original 0.2.2 wheel predates these interfaces.

From an authorized source checkout, create a Python 3.13 environment and activate it before installing the package.

```bash
python -m venv .venv
# Linux or macOS
source .venv/bin/activate
# Windows PowerShell users can instead run .venv\Scripts\Activate.ps1
python -m pip install -e ".[notebooks]"
python -c "import spatialmapkit as smk; print(smk.datasets.list())"
```

Visium HD uses Bin2cell 0.3.5 to aggregate 2 µm bins by published cell membership. Allow several GB of free space for temporary Parquet files.

Use the same environment for your Jupyter kernel. Set SMK_RAW and SPATIALMAPKIT_DATA to a writable directory to reuse downloads. Install curl for range requests. The ATAC example also needs Rscript with Matrix and SeuratObject. Follow the original providers' data terms.

[Start with the kidney tumor example](quick.md).
