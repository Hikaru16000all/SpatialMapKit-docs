# SpatialMapKit documentation

[Read the documentation](https://hikaru16000all.github.io/SpatialMapKit-docs/) · [Browse tutorials](https://hikaru16000all.github.io/SpatialMapKit-docs/tutorials.html) · [中文教程](https://hikaru16000all.github.io/SpatialMapKit-docs/zh/)

SpatialMapKit maps reference cells to tissue locations using shared RNA measurements. These public guides demonstrate mapping and paired feature transfer. Running the Python examples requires separate access to SpatialMapKit.

## Build locally

Use Python 3.13 and run these commands from the repository root.

```bash
python -m pip install -r requirements.txt
python -m sphinx -W -b html -d build/cache guide build/html
python -m sphinx -W -b html -d build/cache-zh guide-zh build/html/zh
```

Open `build/html/index.html`. The public site uses Furo. The guide sources are in `guide/` and `guide-zh/` and GitHub Pages serves `docs/`. Dataset credits and original access links are listed on each tutorial page. No raw data or software distributions are hosted here.
