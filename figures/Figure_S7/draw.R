source("drawing_helpers.R")
d <- read.delim("data/panel_a_all200_multiscreen_heatmap.tsv", check.names = FALSE)
assays <- read.delim("data/panel_a_assay_labels.tsv", check.names = FALSE)
ord <- read.delim("data/panel_a_row_order.tsv", check.names = FALSE)
ord <- ord[order(ord$row_y, decreasing = TRUE), ]
assays <- assays[order(assays$x), ]
imp <- read.delim("data/panel_a_clustering_only_imputation.tsv", check.names = FALSE)
genes <- ord$gene
stopifnot(nrow(d) == 4000L, length(genes) == 200L, nrow(assays) == 20L,
          all(d$gene %in% genes), all(d$assay %in% assays$assay),
          !anyDuplicated(d[, c("gene", "assay")]), nrow(imp) == 2L,
          all(d$y == ord$row_y[match(d$gene, ord$gene)]),
          identical(is.na(d$display_effect), !d$measurement_present),
          sum(d$measurement_present) == 2098L)
observed <- d$measurement_present
stopifnot(max(abs(pmax(-2.5, pmin(2.5, d$effect[observed])) - d$display_effect[observed])) < 1e-10)
width <- 186
height <- 259
dx <- 3.04
dy <- 1.99
heading_h <- 20.8
width_of_matrix <- dx * nrow(assays)
# Preserve the single ordered matrix. Each page quadrant continues the archived
# gene order, proceeding left to right across the top, then across the bottom.
paint_block <- function(x0, y0, index) {
    g <- genes[index]
    z <- d[d$gene %in% g, ]
    ix <- match(z$assay, assays$assay)
    iy <- match(z$gene, g)
    x <- function(i) x0 + (i - .5) * dx
    y <- function(i) y0 + (i - .5) * dy
    tile(x(ix), y(iy), dx + .01, dy + .01, scale_colour(z$display_effect, 2.5))
    # All names remain visible, including the original unresolved mapping label.
    face <- ifelse(g == "SQLE", "bold", "plain")
    label(rep(x0 - 1.2, length(g)), y(seq_along(g)), g, pt = 5.75, just = "right", face = face)
    for (edge in c(4, 8, 12, 13, 14))
        rule(x0 + dx * edge, x0 + dx * edge, y0, y0 + length(g) * dy, col = "white", lwd = 0.55)
    for (i in c(10, 20, 30, 40))
        rule(x0 - .35, x0 + width_of_matrix, y0 + i * dy, col = "#FCFAF8", lwd = .36)
    for (i in seq_len(nrow(assays)))
        label(x(i), y0 - .7, assays$label[i], 5.75, just = c("left", "centre"), rot = 90)
    for (i in 1:3)
        label(x(2.5 + (i - 1) * 4), y0 - 13.6, c("17K","3K","hTF")[i], 5.8)
    rule(x0, x0 + 14 * dx - .4, y0 - 15.5, col = neg, lwd = .8)
    rule(x0 + 14 * dx + .4, x0 + 20 * dx, y0 - 15.5, col = "#9878CF", lwd = .8)
    label(x(7.5), y0 - 17.6, "Hamilton et al.", 6.5)
    label(x(17.5), y0 - 17.6, "Emmer et al.", 6.5)
    label(x0 - 1.2, y0 - 3.3, paste0(index[1], "–", tail(index, 1)), 6.0, just = "right")
}
paint <- function() {
    grid.newpage()
    paint_block(21, 22.1, 1:50)
    paint_block(112, 22.1, 51:100)
    paint_block(21, 145.0, 101:150)
    paint_block(112, 145.0, 151:200)
    label(52, 251.7, "LDL-uptake sorting enrichment (log₂)", 7.0, just = "right")
    scale_bar(55, 251.7, 45, 2.5, c("−2.5", "0", "+2.5"))
    tile(119, 251.7, 3.2, 2.3, missing)
    label(122, 251.7, "Unmeasured", 6.6, just = "left")
}
export_figure("Supplementary_Figure_S18", width, height, paint)

