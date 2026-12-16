# Run from the repository root with Rscript --vanilla tests/test_gsea_pdf_export.R.
read_saver <- function(template) {
  lines <- readLines(template)
  start <- which(startsWith(lines, "save_enrichment_plot <- function("))
  end <- which(seq_along(lines) > start & lines == "}")[1]
  env <- new.env()
  eval(parse(text = lines[start:end]), envir = env)
  env$save_enrichment_plot
}

check_page <- function(path) {
  if (nzchar(Sys.which("pdfinfo"))) {
    info <- system2("pdfinfo", shQuote(path), stdout = TRUE, stderr = TRUE)
    stopifnot(is.null(attr(info, "status")), any(grepl("^Pages:\\s+1\\s*$", info)))
  } else {
    # R's PDF device writes uncompressed page dictionaries.
    lines <- readLines(path, warn = FALSE, skipNul = TRUE)
    pages <- grep("/Type[[:space:]]+/Page[[:space:]]", lines, value = TRUE, useBytes = TRUE)
    stopifnot(length(pages) == 1L, grepl("/Contents", pages, fixed = TRUE))
  }
}

set.seed(100)
genes <- paste0("g", seq_len(500))
gene_stats <- setNames(seq(4, -4, length.out = length(genes)), genes)
terms <- data.frame(
  term = rep(c("positive", "negative"), each = 25),
  gene = genes[c(seq(2, 74, 3), seq(422, 494, 3))]
)
gsea <- clusterProfiler::GSEA(gene_stats, TERM2GENE = terms, pvalueCutoff = 1, verbose = FALSE)
plain <- ggplot2::ggplot(data.frame(x = 1:3, y = 1:3), ggplot2::aes(x, y)) +
  ggplot2::geom_point() + ggplot2::ggtitle("Ordinary ggplot export")

args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args)) args[[1]] else tempfile("gsea-pdf-")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
for (name in c("de_core", "de_core_chrom")) {
  save_plot <- read_saver(file.path("src/omnomnomics/workflow/templates", paste0(name, ".R.tmpl")))
  for (term in c("positive", "negative")) {
    plot <- enrichplot::gseaplot2(gsea, geneSetID = term, title = paste(term, "synthetic contrast"))
    stopifnot(length(plot) == 3L, inherits(plot, "gglist"))
    pdf <- file.path(out_dir, paste0(name, "-", term, ".pdf"))
    stopifnot(isTRUE(save_plot(plot, pdf, width = 10, height = 6)))
    check_page(pdf)
    if (nzchar(Sys.which("pdftotext"))) {
      labels <- system2("pdftotext", c(shQuote(pdf), "-"), stdout = TRUE, stderr = TRUE)
      stopifnot(is.null(attr(labels, "status")),
                any(grepl(paste(term, "synthetic contrast"), labels, fixed = TRUE)),
                any(grepl("Running Enrichment Score", labels, fixed = TRUE)),
                any(grepl("Rank in Ordered Dataset", labels, fixed = TRUE)))
    }
  }
  pdf <- file.path(out_dir, paste0(name, "-plain.pdf"))
  stopifnot(isTRUE(save_plot(plain, pdf)))
  check_page(pdf)
  cat(name, "positive and negative GSEA curves and ordinary ggplot exported one page each.\n")
}
