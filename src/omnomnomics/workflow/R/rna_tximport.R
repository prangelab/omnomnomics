args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 3L)
mapping <- utils::read.delim(args[[1L]], colClasses = "character", check.names = FALSE)
out <- args[[2L]]
files <- args[-c(1L, 2L)]
names(files) <- basename(dirname(files))
stopifnot(!anyDuplicated(names(files)))

txi <- tximport::tximport(
  files, type = "salmon", tx2gene = mapping, countsFromAbundance = "no",
  dropInfReps = TRUE
)
stopifnot(identical(colnames(txi$counts), names(files)))
for (name in c("counts", "abundance", "length")) {
  values <- txi[[name]]
  stopifnot(
    identical(dimnames(values), dimnames(txi$counts)),
    all(is.finite(values)), all(values >= 0)
  )
}
stopifnot(all(txi$length > 0))
saveRDS(txi, file.path(out, "tximport.rds"), version = 3)
for (name in c("counts", "abundance", "length")) {
  filename <- switch(name, counts = "gene_estimated_fragments.tsv",
                     abundance = "gene_tpm.tsv", length = "gene_effective_length.tsv")
  tab <- data.frame(Geneid = rownames(txi[[name]]), txi[[name]], check.names = FALSE)
  utils::write.table(tab, file.path(out, filename), sep = "\t", quote = FALSE, row.names = FALSE)
}
