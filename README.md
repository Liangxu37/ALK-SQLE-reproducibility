# ALK inhibitor–associated dyslipidemia and hepatic SQLE

Analysis and figure code for **Hepatic SQLE is a candidate target for hypercholesterolemia during ALK inhibitor therapy in lung cancer**. The repository covers Figures 1–7 and S1–S22.

Start with the [figure reproduction guide](docs/FIGURES.md) for a figure-by-figure guide to sources, inputs, analysis scripts, plotting scripts and expected outputs. [figure_map.tsv](figure_map.tsv) contains the same information in a tabular format.

## Repository layout

| Path | Contents |
| --- | --- |
| `clinical_functional_analysis/` | Clinical trial tables, lipidomics, functional screens and target prioritization |
| `transcriptome_analysis/` | Mouse liver, HepG2 and tumor expression analyses |
| `spatial_analysis/` | Liver dualSIMS and Visium analyses |
| `singlecell_analysis/` | Tumor immune programs, T-cell receptors, macrophage states and cell communication |
| `metabolism_analysis/` | Human-GEM reaction and metabolite-neighborhood analyses |
| `structural_analysis/` | SQLE screening, trajectory analysis and optional computational-engine entry points |
| `figures/` | Plotting sources by manuscript figure number, with a shared immune supplement renderer |
| `environments/` | Python requirements, R package versions and a separate structural environment |
| `validation/` | Numerical comparison code and historical reference reports |

R scripts retain their `.R` extension and run with Rscript. Python scripts use `.py` for the module dispatcher, file preparation, verification, and analyses implemented in Python. The source tree is organized by analysis module. `prepare` stages the scripts under the paths expected by the original analyses, using [script_map.tsv](workflow/script_map.tsv). Run commands from the repository root. Generated results stay in the selected work directory.

## Environment

Use Linux or WSL with Python 3.11 or newer, Cairo, fontconfig, librsvg, Poppler tools and gzip. The archived reference environment used Ubuntu 22.04, R 4.1.2 and Bioconductor 3.14. The [R package version table](environments/R_packages.tsv) records the versions used for the archived analyses; install the listed CRAN and Bioconductor packages in an isolated R library. Figure rendering additionally requires an authorized local Times New Roman font installation. Allow at least 12 GB for the inputs and generated outputs.

```sh
python3.11 -m venv .venv
. .venv/bin/activate
python -m pip install -r environments/requirements.txt
export FIGURE_FONT_DIR=/absolute/path/to/TimesNewRoman
```

See [execution environments](environments/README.md) for package and glyph details. The font directory must contain `times.ttf`, `timesbd.ttf`, `timesi.ttf` and `timesbi.ttf`. For the structure module use a separate Conda environment. This environment is needed when running `analyse all`.

```sh
conda env create -f environments/structure.yml
export SQLE_PYTHON="$(conda run -n sqle-analysis python -c 'import sys; print(sys.executable)')"
```

## Prepare data and run

Obtain the companion archive `ALK-SQLE-verified-inputs.tar.gz` separately from the code. See [Data and reference files](docs/DATA.md) for the original sources and the scope of the archive. The default work directory is `.work/`; use `--work` on each command to select another directory.

```sh
python run.py check-data --archive /path/to/ALK-SQLE-verified-inputs.tar.gz
python run.py prepare --archive /path/to/ALK-SQLE-verified-inputs.tar.gz
python run.py list-figures
python run.py analyse functional
python run.py figure F1
```

The functional module writes tables to `.work/functional/`. Figure 1 is exported to `.work/plates/Figure_1.pdf`. To run the whole standard workflow in the configured environment:

```sh
python run.py analyse all
python run.py figure all
python run.py verify
```

`verify` compares newly generated analysis tables against the archived figure-value tables and writes `.work/numerical_validation.json`. The [numerical comparison report](validation/numerical_checks.json) records the checks performed during packaging. The standard workflow uses the processed inputs described in the figure guide. In particular, S2 redraws a saved R graphics object, S3 assembles archived vector layers, and several figures draw from frozen numerical tables even when an upstream analysis can also be recalculated. Optional upstream commands are `python run.py analyse tumor-full` and `python run.py analyse liana-refit`. Set `LIANA_PYTHON` to the executable of an environment with LIANA 1.6.1, Scanpy 1.10.4 and anndata 0.11.4 for the latter.

See [Figure 1 source verification](docs/FIGURE_1_AUDIT.md) for the recovered script version and [Packaging validation](validation/PACKAGING.md) for the checks completed during packaging.
