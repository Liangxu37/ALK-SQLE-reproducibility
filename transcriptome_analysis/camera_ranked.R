# CAMERA pre-ranked, with the gene ranks and tie correction computed once per signature.
camera_ranked <- function(statistic, index, inter_gene_cor = 0.01) {
    stopifnot(!anyNA(statistic), length(statistic) >= 3L, abs(inter_gene_cor) < 1)
    ranks <- rank(statistic)
    n <- length(ranks)
    counts <- table(ranks)
    tie_correction <- 1 - sum(counts * (counts + 1) * (counts - 1)) /
        (n * (n + 1) * (n - 1))

    n_in <- lengths(index)
    n_out <- n - n_in
    rank_sums <- vapply(index, function(genes) sum(ranks[genes]), numeric(1))
    u <- n_in * n_out + n_in * (n_in + 1) / 2 - rank_sums
    centre <- n_in * n_out / 2
    variance <- n_in * n_out * (n + 1) / 12
    correlated <- inter_gene_cor != 0 & n_in > 1
    m <- n_in[correlated]
    r <- n_out[correlated]
    variance[correlated] <- (
        asin(1) * m * r +
        asin(0.5) * m * r * (r - 1) +
        asin(inter_gene_cor / 2) * m * (m - 1) * r * (r - 1) +
        asin((inter_gene_cor + 1) / 2) * m * (m - 1) * r
    ) / 2 / pi
    sd <- sqrt(variance * tie_correction)
    down <- pt((u - 0.5 - centre) / sd, df = Inf, lower.tail = FALSE)
    up <- pt((u + 0.5 - centre) / sd, df = Inf)
    out <- data.frame(
        NGenes = as.numeric(n_in),
        Direction = ifelse(down < up, "Down", "Up"),
        PValue = 2 * pmin(down, up),
        row.names = names(index)
    )
    if (nrow(out) > 1L) out$FDR <- p.adjust(out$PValue, method = "BH")
    out
}
