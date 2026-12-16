args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
shared <- normalizePath(args[[1]], mustWork = TRUE)
source(file.path(shared, "plots_volcano.R"))
source(file.path(shared, "qc_plots.R"))
source(file.path(shared, "plots_heatmap.R"))

set.seed(2026)
n <- 40000L
table <- data.frame(log2FoldChange = rnorm(n), padj = runif(n))
samples <- paste0("sample", seq_len(24))
vst <- matrix(rnorm(n * length(samples)), nrow = n, dimnames = list(NULL, samples))
metadata <- data.frame(sample_id = samples, condition = rep(c("A", "B"), each = 12))
message("Explorer R ", getRversion(), "; library ", .Library)
grDevices::pdf(NULL)
for (i in seq_len(5)) {
  timing <- system.time({
    vdf <- build_volcano_data(table)
    print(plot_volcano(vdf))
    scores <- build_pca_scores(vst, metadata)
    print(plot_pca_scores(scores, color_by = "condition"))
    pheatmap::pheatmap(row_zscore(vst[seq_len(50), ]))
  })
  message(sprintf("Plot batch %d: %.3f s elapsed", i, timing[["elapsed"]]))
}
grDevices::dev.off()
