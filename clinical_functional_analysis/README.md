# Clinical adverse events, hepatic lipids and LDL-uptake screens

Use Python 3.11 or newer with openpyxl 3.1.5 and PyMuPDF 1.27 or newer. The analysis uses the local `inputs/` directory, verifies each input against its SHA-256 and writes tab-delimited files and a JSON summary.

```sh
python -m pip install openpyxl==3.1.5 PyMuPDF==1.27.2.2
python run.py --out output
```

- **Figure 1a.** Extract any-grade event counts and treated safety populations from Appendix Table A1 of the CROWN five-year report (PMID 38819031). Estimate absolute differences in percentage points and Newcombe 95% confidence intervals using Wilson limits without continuity correction.
- **Figure 1b–c.** Read the published medians and quartiles for each lipid species directly from supplementary Tables S1–S7 of Verdura et al. (PMID 36077379). Divide the median under 1 μM lorlatinib by the untreated median. Summarize ratios across species within each class. The source document prints “LPC 16:e”; the publication plots use the normalized identifier LPC 16:0e.
- **Figure 2b–c.** Join the two primary Emmer screens (PMID 33513160) to the 522F_SS_b30_t30 Hamilton screen (PMID 37228746). Resolve HGNC symbols using the bundled snapshot. Use the published directional FDR for Emmer and the published minimum FDR and associated effect for Hamilton. Replication requires concordant signed effects at FDR <0.05 in Hamilton and in at least one Emmer medium. The deposited R-HSA-191273 membership list contains 27 genes. The output contains all resolved genes as well as the intersection.
- **Figure 3.** Read gene-level and individual guide effects from Supplementary Tables S10 and S14 of Emmer et al. Count the positive SQLE guides by LDLR genotype and lipoprotein condition.

Each workbook and published PDF is included alongside its source link in `input_manifest.json`. A successful run reproduces 108/149 versus 5/142 cases of hypercholesterolemia, 111/124 increased hepatic lipid species, 16 replicated genes and one intersection with the sterol program (SQLE). Source counts and numeric results are available at full precision in `output/`.

