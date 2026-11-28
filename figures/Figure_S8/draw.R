source("drawing_helpers.R")
d <- read.csv("data/Figure5c_all_named_molecule_associations.csv", check.names = FALSE)
key <- read.csv("data/Figure5c_molecule_display_key.csv", check.names = FALSE)
pool <- read.csv("data/protein_ion_spatial_block_associations.csv", check.names = FALSE)
# Preserve the archived assay protein labels and the original plotted molecular order.
first <- c("Glul", "Alb", "Hepppar1", "EGFR NaKATPase", "CD32", "CD34", "LYVE1", "SMA", "CD68", "CD45")
proteins <- c(first, setdiff(unique(d$Protein), first))
mol <- key$display
stopifnot(length(proteins) == 14L, length(mol) == 35L, nrow(d) == 490L,
          nrow(pool) == 2512L, sum(d$FDR < .05) == 40L,
          !anyDuplicated(d[, c("Protein", "Molecule")]), all(d$estimable),
          all(d$spatial_blocks == 25L), all(d$donors == 1L),
          setequal(d$Molecule, mol))
family_match <- match(paste(d$protein, d$ion), paste(pool$protein, pool$ion))
stopifnot(!anyNA(family_match), isTRUE(all.equal(d$FDR, pool$FDR[family_match])),
          isTRUE(all.equal(d$partial_spearman, pool$partial_spearman[family_match])))
w <- 155
h <- 159
x0 <- 40
y0 <- 25
dx <- 7.5
dy <- 3.32
sx <- function(i) x0 + (i - .5) * dx
sy <- function(i) y0 + (i - .5) * dy
paint <- function() {
    grid.newpage()
    ix <- match(d$Protein, proteins)
    iy <- match(d$Molecule, mol)
    tile(sx(ix), sy(iy), dx - .13, dy - .10, scale_colour(d$partial_spearman, .85))
    label(sx(seq_along(proteins)), rep(y0 - 1.2, length(proteins)),
          proteins, 7.2, just = c("left", "centre"), rot = 55)
    label(rep(x0 - 2.6, length(mol)), sy(seq_along(mol)), mol, 7.1, just = "right")
    mark <- d$FDR < .05
    grid.circle(x = mm(sx(ix[mark])), y = yt(sy(iy[mark])), r = mm(.50),
                gp = gpar(fill = "white", col = ink, lwd = .55))
    # Separate fatty acids, other assigned lipids and other assigned metabolites.
    for (cut in c(8L, 30L))
        rule(x0 - 1.4, x0 + 14 * dx, y0 + cut * dy, col = "#889DA1", lwd = .48)
    label(38, 149.3, "Partial Spearman correlation", 7.2, "right")
    scale_bar(40, 149.3, 46, .85, c("−0.85", "0", "+0.85"))
    grid.circle(x = mm(101), y = yt(149.3), r = mm(.70), gp = gpar(fill = "white", col = ink, lwd = .65))
    label(103.1, 149.3, "FDR < 0.05", 7.2, "left")
}
export_figure("Supplementary_Figure_S17", w, h, paint)

