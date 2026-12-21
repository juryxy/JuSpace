# JuSpace for Python

Python GUI and command-line implementation of JuSpace v2.1. Includes all eight computing options, Spearman/Pearson correlations, multiple regression, T1 adjustment, permutation inference, plots, and result exports. MATLAB/SPM is not required to run the Python application.

## Install

Clone/download the JuSpace repository and open its `JuSpace_python` folder. Install **Python 3.12 or newer** with pip and venv support first. Python 3.12 is the tested interpreter. A desktop session is required for the GUI; headless analyses use the CLI.

| Platform | Setup (once) | Launch GUI |
|---|---|---|
| Windows | `setup.bat` or `powershell -File setup.ps1` | Double-click `launch.bat` or run `powershell -File launch.ps1` |
| macOS | `./setup.command` | Double-click `launch.command` or run `./launch.sh` |
| Linux | `./setup.sh` | `./launch.sh` |

Run these commands from this folder. If a ZIP extraction does not preserve executable permissions on macOS/Linux, run `chmod +x setup.sh setup.command launch.sh launch.command`. Alternatively, use `sh setup.sh` and `sh launch.sh`. Shell launchers resolve their own folder and forward arguments without changing your working directory.

Setup creates `.venv`, installs this package in editable mode, and downloads the pinned atlas/template bundle. It verifies checksums and converts the original spatial-null matrices losslessly into NumPy `.npz` files. Subsequent analysis reads NPZ files and does not require MATLAB null-map files. Setup needs internet access; normal use is offline after installation. No template binaries are duplicated in this source folder.

On Linux, install your distribution's Python venv/pip packages if missing and the Qt platform libraries required by PySide6 (including the xcb cursor library on X11). Windows has been tested locally. macOS/Linux launchers are supplied, but native GUI execution on those platforms has not yet been verified.

For software-only installation: `python scripts/setup.py --skip-assets` (use `python3` on macOS/Linux). Download assets later with the environment's Python: `python scripts/download_assets.py`. Setup also accepts `--test` to install pytest.

## GUI

1. Select the atlas, computing option, output directory, result name, and image sets in **Inputs**. Paired designs require matching image counts and row order.
2. Select maps and the method in **Templates and Metrics**. Configure permutations and optional T1 adjustment.
3. Run the analysis, inspect plots/tables, or export figures. Selections remain visible when focus changes.

Results are saved as MATLAB-compatible MAT, semicolon-delimited CSV, and JSON settings. Designs 1–3 also save a regional NIfTI image. The application opens NIfTI/Analyze images, supports 4D volumes and `filename,1` notation, and can reload saved settings/results. MAT output is an interchange format; MATLAB is not a runtime dependency.

## One-command analysis

After setup, run the launcher with `run` and analysis arguments. All 71 PET/cellular templates are selected by default:

```powershell
# Windows
.\launch.bat run --set1 "C:\images\Group1" --set2 "C:\images\Group2" --design 1 --metric spearman --permutations 1000 --output-dir "C:\results" --name MyAnalysis
```

```sh
# macOS or Linux
./launch.sh run --set1 /path/to/Group1 --set2 /path/to/Group2 --design 1 --metric spearman --permutations 1000 --output-dir /path/to/results --name MyAnalysis
```

With `.venv` activated, the equivalent commands are `juspace run ...` or `python -m juspace run ...`. `juspace` without arguments opens the GUI. `juspace run --help` lists every argument. See [CLI and Python API](docs/CLI.md).

## Call from Python

```python
from juspace.api import analyze

results = analyze("/path/to/Group1", set2="/path/to/Group2",
                  design=1, metric="spearman", templates="all",
                  permutations=1000, adjust_t1=False, seed=42,
                  output_dir="/path/to/results", name="MyAnalysis")
print(results["saved_path"])
```

See the runnable [example function](examples/run_juspace.py). The GUI, CLI, and API use the same analysis pipeline.

## Numerical behavior and validation

The implementation preserves the original v2.1 numerical conventions. Read [compatibility notes](COMPATIBILITY.md), especially for spatial inference and rank-deficient multiple regression.

The [final comparison report](docs/validation/REPORT.md) covers 48 configurations with all 71 maps, 29 images per group, and 1,000 permutations. Observed coefficients agreed throughout; 40 configurations also matched every checked stage, including exact p-values. Eight rank-deficient spatial-regression cases retain documented p-value differences. The public report contains aggregate summaries and stage checks, not participant data or local paths.

Run the standalone unit tests after `python scripts/setup.py --test`: `python -m pytest -q`. Asset-dependent checks skip when templates have not been installed. MATLAB audit runners and MATLAB-generated test fixtures are not part of this distribution.

## Assets and storage

**The GitHub source folder does not contain the binary maps. Run setup before launching.** Setup downloads all 3 atlases, 44 PET maps, 27 cellular/mRNA maps, T1/masks, and 71 spatial-null matrices. Null matrices are converted to `.npz` automatically. The original source assets remain in the repository's `JuSpace_v2` folder; Python installs its own verified copies into `JuSpace_python/data`.

If setup was skipped or interrupted, rerun it, or repair/download the assets from this folder:

```powershell
# Windows, after the virtual environment has been installed
.\.venv\Scripts\python.exe scripts\download_assets.py
```

```sh
# macOS/Linux, after the virtual environment has been installed
./.venv/bin/python scripts/download_assets.py
```

The downloader reuses verified files, so it can safely be rerun after an interrupted download. Internet access is required for missing files. If no atlas is installed, the GUI displays setup instructions instead of opening with an empty atlas list.

The downloader is pinned to JuSpace commit `99c08a889b292d1f28a89aa12df25663243f16c8`. `assets-manifest.json` records upstream URLs and checksums for 44 PET maps, 27 cellular/mitochondrial maps, three atlases, T1, citations, and spatial-null caches.

Installed assets live in `data/`; bundled nulls in `data/nullMaps/<atlas>/*.npz`; generated/extended nulls in `.null-cache/`. Set `JUSPACE_DATA_DIR` before starting Python to use another compatible asset bundle containing NPZ null matrices. Results, assets, caches, virtual environments, and logs are ignored by Git.

## Attribution and license

Python adaptation of JuSpace by Juergen Dukart and colleagues, INM7, Forschungszentrum Juelich. Licensed under **CC BY-NC-SA 4.0**, retaining the upstream license in [LICENSE.md](LICENSE.md). Python dependencies retain their respective licenses. Changes include Python numerical implementations, a Qt GUI, CLI/API, cross-platform launchers, and NPZ cache storage.

Please cite Dukart et al. (2021), *JuSpace: A tool for spatial correlation analyses of magnetic resonance imaging data with nuclear imaging derived neurotransmitter maps*, Human Brain Mapping 42(3):555–566, [doi:10.1002/hbm.25244](https://doi.org/10.1002/hbm.25244), and the sources for every selected template. Template references are downloaded to `data/Sources_templates_release.md` and are available through the GUI Help menu.
