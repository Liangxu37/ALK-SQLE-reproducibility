# Reproduction verification

All 12 standard analysis modules were executed from prepared input copies under Ubuntu 22.04.5 LTS (arm64), R 4.1.2, Bioconductor 3.14 and Python 3.11.18. The metabolism module was run in a parallel prepared workspace. Its three scripts and 11 input files, including the regenerated mouse tables, matched the main run by SHA-256 before the combined validation.

| Check | Result |
| --- | --- |
| Input integrity | All 1,276 companion entries verified against the byte counts and SHA-256 values. |
| Numerical values | All 18 comparison families passed, covering 129,965 rows and 533,235 values. See [numerical_checks.json](numerical_checks.json) for the individual tables, differences and tolerances. |
| Figures | All 7 main and 22 supplementary PDFs generated. Each was compared against its submitted counterpart, using the embedded graphics on pp. 3–24 for the supplements. The normalized extracted text and every numerical label matched for all 29 figures. Raster differences remain due to rendering and placement. See [figure_checks.tsv](figure_checks.tsv). |
| Functional analyses | Reproduced CROWN counts of 108/149 versus 5/142, 111 of 124 lipids with ratios above one, and SQLE as the only reproduced sterol-pathway hit among 27 genes. The LDLR-background figure checks compare all 60 guide observations and the four SQLE gene estimates. |
| Structure analyses | Recovered 943 initial parents and ranks for 45 compounds, verified 6,000 trajectory geometry frames and 600 endpoint frames. An independent Vina 1.2.7 run reproduced scores for all 2,368 qualified fixed poses with zero reported error. Independent GNINA and Amber reruns checked all 316 fixed poses and 600 endpoint frames. See the [engine verification report](STRUCTURAL_ENGINES.md). |
| Ranked CAMERA runtime | The revised implementation computes the ranks and tie adjustment once per signature. All 54 hepatic and host-program TSV files were byte-identical to the corresponding full runs with the original limma calls. |
| Figure 1 script | The recovered source matches the archive's original SHA-256. See the [audit](../docs/FIGURE_1_AUDIT.md). |

The standard analysis is defined by the input starting points in the [figure guide](../docs/FIGURES.md). The original DCD trajectories and the separate upstream tumor enrichment and LIANA refit commands were outside the executed workflow. Figures S2 and S3 were regenerated from their archived plot object and vector layers, respectively.
