# Installation

The documentation is public. Running these examples requires access to the development version of SpatialMapKit with the Mapping and bench APIs. The original 0.2.2 wheel predates these interfaces.

From an authorized source checkout, create a Python 3.13 environment and activate it before installing the package.

```bash
python -m venv .venv
# Linux or macOS
source .venv/bin/activate
# Windows PowerShell users can instead run .venv\Scripts\Activate.ps1
python -m pip install -e ".[notebooks,benchmark]"
python -c "import spatialmapkit as smk; print(smk.datasets.list())"
```

The Visium HD example also uses Scanpy. Install it with `python -m pip install scanpy` if needed.

Try the [offline example](quick.md) first. For real examples, set `SPATIALMAPKIT_DATA` to a writable data directory. Each dataset page identifies the original provider. Follow its terms of use.

## Image readers

Install Pillow, tifffile and imagecodecs for microscopy images. The RNA projection uses scikit-learn and threadpoolctl. The notebooks extra includes these packages in the current source checkout. For archive range requests, install curl and ensure the server returns partial content.
