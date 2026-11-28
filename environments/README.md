# Execution environments

The verified run used Ubuntu 22.04.5 LTS (arm64), Python 3.11.18, R 4.1.2 and Bioconductor 3.14. [R_packages.tsv](R_packages.tsv) lists the exact R package versions checked before running. [requirements.txt](requirements.txt) records all 34 resolved packages in the Python environment used for the standard analysis and figures. [structure.yml](structure.yml) defines the separate Conda environment for the structural analysis.

## Ubuntu 22.04 setup

Install the R packages and system libraries from the Ubuntu 22.04 package repositories. In a fresh Ubuntu container, run:

```sh
apt-get update
apt-get install --no-install-recommends \
  r-base r-base-dev r-cran-ggplot2 r-cran-patchwork r-cran-ggrepel \
  r-bioc-edger r-bioc-limma r-bioc-complexheatmap r-bioc-biocparallel \
  r-cran-data.table r-cran-jsonlite r-cran-ragg r-cran-svglite r-cran-isoband \
  r-cran-systemfonts r-cran-mass r-cran-dplyr r-cran-tidyr r-cran-circlize \
  r-cran-statmod r-cran-rcpp r-cran-bh r-cran-fastmatch r-cran-biocmanager \
  r-cran-gridextra fontconfig fonts-dejavu-core librsvg2-2 libcairo2 poppler-utils gzip
```

For the optional complete tumor enrichment run, install [fgsea 1.20.0](https://bioconductor.org/packages/3.14/bioc/src/contrib/fgsea_1.20.0.tar.gz) from Bioconductor 3.14 using `R CMD INSTALL fgsea_1.20.0.tar.gz`. Use CPython 3.11 and install the pinned Python requirements in a virtual environment. Use Conda or Micromamba for the independent structure environment.

For PDF rendering, provide authorized Times New Roman font files through `FIGURE_FONT_DIR` as described in the main README. DejaVu Serif provides the PDF subscript fallback when the Times font lacks that glyph. Set `FIGURE_SYMBOL_FONT` to override its font file path. Cairo may additionally use an installed font with subscript coverage when rendering R graphics.

## Dependency corrections

- ReportLab 5.1.1 requires Pillow 13 or later. The released requirements pin Pillow 13.0.0 so the environment can be installed with the normal dependency resolver.
- Vina 1.2.7 is installed from Conda Forge. The previous PyPI source build failed on Linux arm64 without Boost, although the default structural analysis uses archived scoring data.
- The R package versions above are preserved. In particular, the archived Figure S2 plot uses ggplot2 3.3.5 and patchwork 1.1.1.
