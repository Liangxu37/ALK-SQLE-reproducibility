# Independent structural engine verification

The supplied fixed poses and Amber topology and trajectory files were used for new engine calculations. Both Figures 6 and 7 were re-rendered in a separate workspace from the corresponding new values. Extracted PDF text, including numerical labels, matched the standard figure reproductions.

| Check | Result |
| --- | --- |
| GNINA 1.3.3 | All 316 poses were rescored. Maximum absolute differences from the archived SDF fields were 2.38e-06 pK for CNNaffinity, 2.98e-07 for CNNscore, and 0 kcal/mol for the empirical score. |
| Figure 6b | All 45 overall and per-receptor CNNaffinity rankings matched, as did the archived Vina and Vinardo rank columns. The largest pK difference was 2.5e-06 overall, 5e-06 for 6C6N, and 5e-06 for 6C6P. |
| Figure 6d controls | All 8 comparison directions matched. The active ligand scored higher in 7 of 8 comparisons. The maximum difference in the active-minus-comparator pK was 1e-05. |
| AmberTools 24.8 | All six replicates completed. The 600 frame indices and 15 energy terms matched the Figure 7e source table within 0.002 kcal/mol. The maximum absolute difference for `DELTA TOTAL` was 0 kcal/mol. |
| Figure 7e summaries | Maximum absolute differences were 0 kcal/mol for the six replicate means and 0 kcal/mol for the quartile endpoints. |

Belumosudil retained first place overall and for both receptors. Its rerun CNNaffinity estimates were 8.3821675 pK overall, 8.365900 pK for 6C6N and 8.398435 pK for 6C6P.

| Compound | Seed | Frames | Rerun mean (kcal/mol) | Figure mean (kcal/mol) | Rerun Q1 (kcal/mol) | Rerun Q3 (kcal/mol) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| belumosudil | 17117 | 100 | -66.544484 | -66.544484 | -68.843964 | -64.420833 |
| belumosudil | 27117 | 100 | -64.921910 | -64.921910 | -66.794566 | -62.677046 |
| belumosudil | 37117 | 100 | -66.523278 | -66.523278 | -68.194032 | -64.804328 |
| terbinafine | 17117 | 100 | -56.081353 | -56.081353 | -57.907448 | -54.384187 |
| terbinafine | 27117 | 100 | -55.151363 | -55.151363 | -57.274923 | -53.186630 |
| terbinafine | 37117 | 100 | -48.682898 | -48.682898 | -50.650119 | -46.675167 |

The GNINA run used the official Linux x86-64 v1.3.3 CUDA 12.8 asset under CPU-only scoring on Ubuntu 24.04. Its release asset SHA-256 was `3340c1f49cd3c7c84d8699182a1c6af13c7fa2a22448d1204640446106f72172`. Poses were grouped by receptor, with pose IDs stored as temporary SDF properties. The pilot batch and individual invocations gave identical values for the overlapping poses. [GNINA 1.3.3 release assets](https://github.com/gnina/gnina/releases/expanded_assets/v1.3.3)

The Amber run used the Conda Forge Linux arm64 build `ambertools=24.8=cuda_None_nompi_py311hf7a3be7_104` on Ubuntu 22.04.5 LTS. `MMPBSA.py` used the supplied GB settings and 100 saved frames per replicate. The analysis starts from the supplied frames. New molecular-dynamics production trajectories are outside this run. [AmberTools 24.8 files](https://anaconda.org/conda-forge/ambertools/files?version=24.8)

The [rerun instructions](../structural_analysis/README.md), [machine-readable comparisons](engine_figure_checks.json), [Figure 6b ranks](figure_6b_candidate_ranking.tsv), [Figure 7e energies](figure_7e_replicate_energy.tsv), and [combined structural checks](structural_recalculation_checks.json) accompany the report. All 1,276 input files were verified against the data manifest. The companion archive SHA-256 is `c7192343bf4f34eb677d4ed2b56c7cf2aaed0bc022f732726ddcbe7acb02ed6d`.
