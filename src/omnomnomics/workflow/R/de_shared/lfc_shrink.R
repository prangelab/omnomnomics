shrink_lfc <- function(dds, type, coef, contrast) {
  type <- match.arg(type, c("apeglm", "ashr", "normal"))
  if (type == "ashr" || !"replaceCounts" %in% SummarizedExperiment::assayNames(dds)) {
    return(DESeq2::lfcShrink(dds, coef = coef, contrast = contrast, type = type))
  }

  message("Using outlier-replaced counts for ", type, " LFC shrinkage.")
  if ("useReplaced" %in% names(formals(DESeq2::lfcShrink))) {
    return(DESeq2::lfcShrink(dds, coef = coef, contrast = contrast, type = type, useReplaced = TRUE))
  }

  # Match DESeq2's useReplaced path with older versions: get the test results
  # before substituting the counts in this function's copy of the fitted model.
  res <- if (missing(coef)) {
    DESeq2::results(dds, contrast = contrast)
  } else {
    DESeq2::results(dds, name = coef)
  }
  DESeq2::counts(dds) <- SummarizedExperiment::assay(dds, "replaceCounts")
  DESeq2::lfcShrink(dds, coef = coef, contrast = contrast, res = res, type = type)
}
