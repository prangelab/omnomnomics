# Run from the repository root with Rscript --vanilla tests/test_deseq2_lfc_shrink.R.
suppressPackageStartupMessages(library(DESeq2))

workflow <- file.path("src", "omnomnomics", "workflow")
helper <- readLines(file.path(workflow, "R", "de_shared", "lfc_shrink.R"))

load_contrast_functions <- function(template_name) {
  template <- readLines(file.path(workflow, "templates", template_name))
  helper_line <- which(template == "__LFC_SHRINK_HELPER__")
  stopifnot(length(helper_line) == 1L)
  template <- append(template[-helper_line], helper, after = helper_line - 1L)
  expressions <- parse(text = gsub("__[A-Z0-9_]+__", "NULL", template))
  functions_to_load <- c("shrink_lfc", "resolve_factor_coefficient", "shrink_factor_contrast")
  environment <- new.env()
  for (expression in expressions) {
    if (is.call(expression) && identical(expression[[1L]], quote(`<-`)) &&
        is.symbol(expression[[2L]]) && as.character(expression[[2L]]) %in% functions_to_load) {
      eval(expression, envir = environment)
    }
  }
  stopifnot(all(functions_to_load %in% ls(environment)))
  environment
}

expect_equal <- function(actual, expected) {
  comparison <- all.equal(actual, expected, tolerance = 1e-8)
  if (!isTRUE(comparison)) stop(paste(comparison, collapse = "\n"))
}

make_model <- function(matrix, samples, tximport) {
  if (!tximport) return(DESeqDataSetFromMatrix(matrix, samples, ~ condition))
  transcript_length <- outer(seq_len(nrow(matrix)), seq_len(ncol(matrix)), function(i, j) 300 + i + 25 * (j %% 3))
  dimnames(transcript_length) <- dimnames(matrix)
  list_input <- list(
    counts = matrix + 0.1,
    abundance = matrix / transcript_length,
    length = transcript_length,
    countsFromAbundance = "no"
  )
  DESeqDataSetFromTximport(list_input, samples, ~ condition)
}

check_template <- function(template, tximport = FALSE) {
  functions <- load_contrast_functions(template)
  model <- make_model(count_matrix, samples, tximport)
  dds <- DESeq(model, quiet = TRUE)
  original <- counts(dds)
  replaced <- counts(dds, replaced = TRUE)
  stopifnot("replaceCounts" %in% assayNames(dds), original[1, 9] != replaced[1, 9])
  swapped <- dds
  counts(swapped) <- replaced
  coefficient <- resultsNames(dds)[[2L]]
  factor_contrast <- c("condition", "B", "A")
  reverse_contrast <- c("condition", "A", "B")
  direct <- results(dds, name = coefficient)
  factor <- results(dds, contrast = factor_contrast)
  reverse <- results(dds, contrast = reverse_contrast, alpha = 0.05)
  route <- if (tximport) "RNA tximport" else template

  for (method in c("apeglm", "normal")) {
    legacy <- lfcShrink(dds, coef = coefficient, type = method, quiet = TRUE)
    expected <- lfcShrink(swapped, coef = coefficient, res = direct, type = method, quiet = TRUE)
    actual <- functions$shrink_lfc(dds, coef = coefficient, type = method)
    expect_equal(actual$log2FoldChange, expected$log2FoldChange)
    expect_equal(actual$lfcSE, expected$lfcSE)
    expect_equal(actual$pvalue, direct$pvalue)
    expect_equal(actual$padj, direct$padj)
    stopifnot(sign(legacy$log2FoldChange[[1L]]) == -sign(actual$log2FoldChange[[1L]]),
              sign(actual$log2FoldChange[[1L]]) == sign(direct$log2FoldChange[[1L]]))

    forward <- functions$shrink_factor_contrast(dds, factor, "condition", "B", "A", method)
    backward <- functions$shrink_factor_contrast(dds, reverse, "condition", "A", "B", method)
    if (method == "apeglm") {
      expect_equal(forward$log2FoldChange, actual$log2FoldChange)
      expect_equal(backward$log2FoldChange, -forward$log2FoldChange)
      expect_equal(backward$padj, reverse$padj)
    } else {
      # DESeq2's normal method uses an expanded model for a factor contrast.
      reverse_default <- results(dds, contrast = reverse_contrast)
      expected_forward <- lfcShrink(swapped, contrast = factor_contrast, res = factor, type = method, quiet = TRUE)
      expected_backward <- lfcShrink(swapped, contrast = reverse_contrast, res = reverse_default, type = method, quiet = TRUE)
      expect_equal(forward$log2FoldChange, expected_forward$log2FoldChange)
      expect_equal(backward$log2FoldChange, expected_backward$log2FoldChange)
      expect_equal(backward$padj, reverse_default$padj)
    }
    expect_equal(forward$padj, factor$padj)
    cat(sprintf("%s %s: outlier LFC %.3f -> %.3f, Wald p-value %.6g\n",
                route, method, legacy$log2FoldChange[[1L]], actual$log2FoldChange[[1L]], direct$pvalue[[1L]]))
  }
  stopifnot(identical(counts(dds), original), identical(counts(dds, replaced = TRUE), replaced))

  small <- DESeq(model[, c(1:4, 10:13)], quiet = TRUE)
  stopifnot(!"replaceCounts" %in% assayNames(small))
  for (method in c("apeglm", "normal")) {
    expected <- lfcShrink(small, coef = coefficient, type = method, quiet = TRUE)
    actual <- functions$shrink_lfc(small, coef = coefficient, type = method)
    stopifnot(identical(actual, expected))
  }
  cat("No-replacement outputs identical. Original count assay preserved.\n")
}

set.seed(173)
example <- makeExampleDESeqDataSet(n = 240, m = 16, betaSD = 0.8)
count_matrix <- counts(example)
count_matrix[1, ] <- c(104L, 95L, 100L, 102L, 108L, 97L, 110L, 93L,
                        15000L, 52L, 56L, 47L, 57L, 48L, 53L, 55L)
samples <- as.data.frame(colData(example))
cat("R", as.character(getRversion()), "DESeq2", as.character(packageVersion("DESeq2")),
    "apeglm", as.character(packageVersion("apeglm")), "\n")
check_template("de_core.R.tmpl")
check_template("de_core.R.tmpl", tximport = TRUE)
check_template("de_core_chrom.R.tmpl")
cat("DESeq2 shrinkage regression checks passed.\n")
