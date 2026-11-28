suppressPackageStartupMessages(library(grid))
args <- commandArgs(trailingOnly = TRUE)
output_dir <- if (length(args)) args[[1]] else "."
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
font <- "Times New Roman"
ink <- "#26333B"
mid <- "#FFFEFA"
neg <- "#22A9B5"
pos <- "#F5A64B"
missing <- "#D1D9DD"
mm <- function(x) unit(x, "mm")
yt <- function(y) unit(1, "npc") - mm(y)
label <- function(x, y, words, pt = 6.5, just = "centre", rot = 0, face = "plain", col = ink) {
    grid.text(words, x = mm(x), y = yt(y), just = just, rot = rot,
              gp = gpar(fontfamily = font, fontsize = pt, fontface = face, col = col))
}
tile <- function(x, y, w, h, fill, border = NA, lwd = 0.2) {
    grid.rect(x = mm(x), y = yt(y), width = mm(w), height = mm(h),
              gp = gpar(fill = fill, col = border, lwd = lwd))
}
rule <- function(x1, x2, y1, y2 = y1, col = "#9EAFB5", lwd = 0.35) {
    grid.segments(x0 = mm(x1), x1 = mm(x2), y0 = yt(y1), y1 = yt(y2),
                  gp = gpar(col = col, lwd = lwd, lineend = "butt"))
}
scale_colour <- function(v, limit) {
    ramp <- grDevices::colorRampPalette(c(neg, mid, pos), space = "Lab")(241)
    idx <- round((pmax(-limit, pmin(limit, v)) / limit + 1) * 120) + 1L
    result <- ramp[idx]
    result[is.na(v)] <- missing
    result
}
scale_bar <- function(x, y, w, limit, lab) {
    f <- seq(-limit, limit, length.out = 81)
    step <- w / length(f)
    tile(x + (seq_along(f) - .5) * step, y, step + .01, 2.3, scale_colour(f, limit))
    for (i in seq_along(lab))
        label(x + (i - 1) * w / (length(lab) - 1), y + 3.4, lab[i], 6.0)
}
export_figure <- function(name, width, height, paint) {
    outfile <- file.path(output_dir, name)
    grDevices::cairo_pdf(paste0(outfile, ".pdf"), width = width / 25.4,
                         height = height / 25.4, family = font, onefile = TRUE, bg = "white")
    paint()
    grDevices::dev.off()
    svglite::svglite(paste0(outfile, ".svg"), width = width / 25.4,
                     height = height / 25.4, bg = "white", system_fonts = list(serif = font))
    paint()
    grDevices::dev.off()
    grDevices::png(paste0(outfile, ".png"), width = width, height = height,
                   units = "mm", res = 320, type = "cairo", bg = "white")
    paint()
    grDevices::dev.off()
}

