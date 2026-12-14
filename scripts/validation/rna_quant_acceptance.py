#!/usr/bin/env python3
"""Verify the completed fixture and compare RNA-DE with a direct import and fit."""

import argparse
import csv
import json
import os
import subprocess
import zipfile
from pathlib import Path

from omnomnomics import cli, rna_quant


REFERENCE = """
args <- commandArgs(TRUE)
bundle <- args[[1]]
de_root <- dirname(bundle)
source(args[[2]])
names <- c("control_1", "control_2", "treated_1", "treated_2")
quants <- setNames(file.path(args[[3]], names, "quant.sf"), names)
txi <- tximport::tximport(
  quants, type = "salmon",
  tx2gene = read.delim(file.path(bundle, "tx2gene.tsv"), colClasses = "character"),
  countsFromAbundance = "no", dropInfReps = TRUE
)
stored <- readRDS(file.path(bundle, "tximport.rds"))
for (field in c("counts", "abundance", "length")) {
  stopifnot(isTRUE(all.equal(stored[[field]], txi[[field]], tolerance = 1e-10)))
}
meta <- data.frame(condition = factor(c("control", "control", "treated", "treated")), row.names = names)
dds <- DESeq2::DESeqDataSetFromTximport(txi, meta, ~ condition)
dds <- dds[rowSums(DESeq2::counts(dds) >= 10) >= 2, ]
dds <- DESeq2::DESeq(dds, quiet = TRUE)
expected <- DESeq2::results(dds, contrast = c("condition", "treated", "control"))
results <- discover_de_calling(de_root)$analyses[["results"]]$contrast_index
stopifnot(nrow(results) == 1L)
actual <- read.delim(results$de_table, check.names = FALSE)
matched <- match(rownames(expected), actual$gene_id)
stopifnot(!anyNA(matched), expected["gene000", "log2FoldChange"] > 0)
stopifnot(isTRUE(all.equal(actual$log2FoldChange[matched], expected$log2FoldChange, tolerance = 1e-7)))
factors <- read.delim(file.path(de_root, "qc", "normalization_factors.tsv"), row.names = 1, check.names = FALSE)
stopifnot(isTRUE(all.equal(as.matrix(factors), DESeq2::normalizationFactors(dds), tolerance = 1e-7)))
"""


def verify(root):
    root = root.resolve()
    salmon = root / "salmon"
    samples = ["control_1", "control_2", "treated_1", "treated_2"]
    for filename, digest in rna_quant.read_json(root / "fastq_sha256.json").items():
        if rna_quant.sha256(root / "FASTQ" / filename) != digest:
            raise ValueError(f"Original FASTQ changed: {filename}")
    bundle = salmon / rna_quant.QUANT_BUNDLE
    manifest = rna_quant.read_json(bundle / "import.json")
    assert manifest["samples"] == samples and manifest["countsFromAbundance"] == "no"
    for filename, digest in manifest["files"].items():
        assert rna_quant.sha256(bundle / filename) == digest, filename
    quants = salmon / "RNA_quant/salmon"
    targets = set(rna_quant.read_mapping(bundle / "tx2gene.tsv"))
    for sample in samples:
        path = quants / sample
        rna_quant.check_quant(path, targets, sample, manifest["index_id"])
        assert len(rna_quant.read_json(path / "quant.json")["lanes"]) == 2

    controller_logs = sorted((salmon / "run_logs").glob("controller.*.local-*.out"))
    execution_logs = [path for path in controller_logs if ".dry-run." not in path.name]
    full = next(path for path in execution_logs if "quantify_salmon" in path.read_text())
    assert "import_rna_quant" in full.read_text() and "call_DE" in full.read_text()
    assert "run_hisat2" not in full.read_text()
    forced = execution_logs[-1].read_text()
    assert "rule call_DE:" in forced and "rule quantify_salmon:" not in forced
    assert "rule import_rna_quant:" not in forced
    assert any("hard cgroup memory limit" in path.read_text() or "process watchdog" in path.read_text()
               for path in (salmon / "run_logs").glob("omnomnomics.run.*.local-*.log"))

    with (root / "alignment/DE_calling/alignment.raw_read_quant.table.txt").open() as count_file:
        assert sorted(next(csv.reader(count_file, delimiter="\t"))[1:]) == samples
    with zipfile.ZipFile(salmon / "DE_calling/salmon.results.zip") as archive:
        assert "quantification/tximport.rds" in archive.namelist()
        assert "metadata_derived.tsv" in archive.namelist()

    site = cli.load_pipeline_config(cli.DEFAULT_WORKFLOW_CONFIG, root / "site.yaml")
    env_r = rna_quant.executable(site["rna_quant_prefix"], "Rscript")
    # Use the separate tximport namespace but the main DESeq2 and Explorer libraries.
    tximport_library = str(Path(env_r).parent.parent / "lib/R/library")
    expression = (
        "extra <- Sys.getenv('OMNOM_QA_TXIMPORT_LIBRARY'); "
        ".libPaths(c(.libPaths(), extra)); " + REFERENCE
    )
    subprocess.run(
        ["Rscript", "--vanilla", "-e", expression, str(bundle),
         str(cli.WORKFLOW_ROOT / "R/de_shared/io.R"), str(quants)],
        env={**os.environ, "OMNOM_QA_TXIMPORT_LIBRARY": tximport_library}, check=True,
    )
    print(json.dumps({"result": "PASS", "samples": samples, "reference": manifest["index_id"]}))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["verify"])
    parser.add_argument("--root", type=Path, required=True)
    args = parser.parse_args()
    verify(args.root)


if __name__ == "__main__":
    main()
