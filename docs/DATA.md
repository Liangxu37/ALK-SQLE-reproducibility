# Data and reference files

Download `ALK_SQLE_reproducibility.zip` via the manuscript's Zenodo reviewer link. Follow the [download and preparation steps](../README.md#download-and-prepare-the-zenodo-data). [data_manifest.tsv](../data_manifest.tsv) lists the relative path, byte size and SHA-256 of the input and comparison files. `run.py prepare` verifies and extracts those entries and stages the GitHub scripts in the workspace. The standalone `ALK-SQLE-verified-inputs.tar.gz` is also supported when supplied separately.

| Topic | Where to find the inputs |
| --- | --- |
| Clinical safety and lipidomics | The [clinical input manifest](../clinical_functional_analysis/input_manifest.json) links to the CROWN report and published lipid tables. The [Figure 1 source manifest](../figures/Figure_1/source_manifest.json) covers additional panel inputs. |
| Liver and tumor expression | [GSE299455](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE299455), [E-MTAB-11342](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-11342), [GSE188406](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE188406), and LINCS HepG2 Level 5. See the figure guide for the packaged analysis inputs and frozen matrices. |
| LDL uptake and Human-GEM | Published Emmer and Hamilton screen workbooks, an HGNC snapshot, Reactome R-HSA-191273, Human-GEM reference tables and the accompanying source manifests in the archive. |
| Spatial liver data | Tian et al. dualSIMS ([DOI](https://doi.org/10.1016/j.devcel.2024.01.025)) and Guilliams et al. Visium ([DOI](https://doi.org/10.1016/j.cell.2021.12.018), GSM5764424–GSM5764428). |
| Tumor immune data | [GSE274934](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE274934), processed count matrices, published annotations and paired receptor records. The archive also contains frozen LIANA outputs and a NicheNet prior. |
| Structural inputs | DrugCentral records, PDB [6C6N](https://www.rcsb.org/structure/6C6N) and [6C6P](https://www.rcsb.org/structure/6C6P), fixed poses, processed trajectory coordinates, and Amber inputs. Full original DCD trajectories are not in the companion archive. |
| Artwork | Figure S1 credits and reuse terms are listed in [artwork_sources.tsv](../figures/Figure_S1/artwork_sources.tsv). |

[FIGURES.md](FIGURES.md) maps each of the 29 plates to its direct input path and command. Some paths in the extracted archive retain historical figure numbers and script-relative directory names. Cite the underlying sources under their original terms. The archive contains third-party inputs whose public redistribution terms vary.
