# Figure 1 source verification

## Cause of the checksum mismatch

The downloaded `figures/F1/draw.R` contained this extra second line:

```r
install.packages("svglite")
```

Removing that line and its LF terminator from a copy removed exactly 28 bytes. The resulting byte count and SHA-256 match the original archive manifest. The recovered file is [figures/Figure_1/draw.R](../figures/Figure_1/draw.R). Package installation belongs in environment setup.

| Version | Bytes | SHA-256 |
| --- | ---: | --- |
| Downloaded script | 9,827 | `0eaea08fa84c1b50c771a9e2b11ffbd04838de5863393449097e5aff612519fe` |
| Original manifest and recovered script | 9,799 | `19c95790e52ec0ec87c4e9a2cff6335aa054bfc6c3ab263aca6cee607670ebf6` |

The downloaded source folder was preserved. The byte comparison identifies the inserted line; the archive does not record who inserted it.

## Checks after recovery

- Figure 1 source checks passed for 124 lipid species, 1,488 source summary values, 3,771 project-level pathway scores, 15 perturbation conditions and three mouse denominators.
- The recovered script regenerated the vector PDF under Ubuntu 22.04.5 with R 4.1.2. The submitted and regenerated pages both measure 518 × 510 pt. Their extracted text and numerical labels matched after whitespace and minus-sign normalization. Raster rendering was not byte- or pixel-identical. See [figure_checks.tsv](../validation/figure_checks.tsv).
