# Beast validation for local execution

Koen ran the checks on Beast, a Linux x86-64 server, on 11 and 14 December
2026. This record summarizes the console output and controller excerpts he
provided. The full logs and results remain with their run directories on Beast.

## End-to-end results

| Assay | Date | Project directory name | Software and public steps | Observed result |
| --- | --- | --- | --- | --- |
| RNA-seq | 2026-12-11 | `omnom-rna-full.Z23hsV` | `4c51fb7` started 1–12. `2365aee` resumed step 12 from the existing featureCounts table. | Steps 1–12 completed across both runs. The resumed step took 1.75 minutes and produced `DE_calling/omnom-rna-full.Z23hsV.results.zip` (470 KB as reported by `ls -lh`). |
| ATAC-seq | 2026-12-11 | `omnom-chrom-local.WoObGb/atac` | `2365aee`, steps 1–15 from FASTQ | `All done!` after 63.16 minutes, with experiment-level alignment QC and MultiQC. Run ID `2026-12-11.local-151559-125296`. |
| ChIP-seq | 2026-12-14 | `omnom-chip-retest.dQvLOJ/chip` | `d2d1955`, steps 1–15 from FASTQ in a fresh project | `All done!` and exit code 0 after 34.39 minutes, with MultiQC. Run ID `2026-12-14.local-103836-663256`. |

The operator verified three nonempty ChIP outputs after the fresh run.

- `peak_calling/analyze_peaks/summary/analyze_peaks_report.tsv` (569 bytes)
- `DE_calling/chip.chrom.results.zip` (23 MB as reported by `ls -lh`)
- `DE_calling/analyze_peaks_de/summary/analyze_peaks_de_report.tsv` (827 bytes)

ATAC evidence covers successful workflow completion and final reporting.
Separate ATAC artifact verification remains open for its chromatin results ZIP
and post-DE report. Timings are for the specific inputs and host configuration.

## Input datasets and settings

All three tests used the installed human GRCh38 FASTA, GENCODE annotation and
HISAT2 index with fastp trimming. The runs used `--execution local`, eight
logical CPUs and at most two concurrent Snakemake jobs. RNA used a 24 GiB
budget. ATAC and ChIP used 32 GiB. The fresh ChIP run explicitly required
`--local-limits strict`. The earlier ChIP attempt recorded a verified hard RAM
limit and zero swap within its cgroup. The scope was functional workflow
acceptance on public fixtures.

### RNA-seq

The fixture used three paired-end libraries each for UHR and HBR from the
chr22-enriched, downsampled Griffith Lab tutorial archive
`HBR_UHR_ERCC_ds_5pc.tar`. Metadata selected `library` as sample name and
`condition` for grouping, colour and differential analysis.
[Griffith Lab RNA-seq tutorial data](https://rnabio.org/module-01-inputs/0001/05/01/RNAseq_Data/)

### ATAC-seq

Four paired-end ENCODE libraries were staged using the first 5 million
read pairs per library. Each row gives the chosen R1 and R2 files. The run
used MACS3 with `--atac-peak-opt-mode none` and `--spp-gate warn`.
[ENCODE GM12878](https://www.encodeproject.org/experiments/ENCSR637XSC/)
· [ENCODE K562](https://www.encodeproject.org/experiments/ENCSR868FGK/)

| Library | R1 | R2 |
| --- | --- | --- |
| GM12878 replicate 1 | `ENCFF453JCV` | `ENCFF759NXZ` |
| GM12878 replicate 2 | `ENCFF733YOH` | `ENCFF470FPF` |
| K562 replicate 1 | `ENCFF260KVA` | `ENCFF761EDP` |
| K562 replicate 2 | `ENCFF774CPY` | `ENCFF160WRX` |

### ChIP-seq

Four single-end CTCF libraries and one shared input per cell line were staged
using the first 3 million reads per file. The fresh run reused these FASTQs
through symlinks. Metadata bound the controls with `--input-match input_group`.
The run used narrow MACS3 with `--chip-peak-opt-mode none`,
`--chip-input-tracks fold_enrichment` and `--spp-gate warn`.

| Cell line | ENCODE CTCF experiment | ChIP FASTQs | Input experiment and FASTQ |
| --- | --- | --- | --- |
| GM12878 | [ENCSR000AKB](https://www.encodeproject.org/experiments/ENCSR000AKB/) | `ENCFF000ARV`, `ENCFF000ARP` | `ENCSR000AKJ`, `ENCFF000ARK` |
| K562 | [ENCSR000BPJ](https://www.encodeproject.org/experiments/ENCSR000BPJ/) | `ENCFF000PYD`, `ENCFF000PYJ` | `ENCSR000BGG`, `ENCFF000QFL` |

## Recovery and software checks

- RNA public steps 1–7 first passed on `4c51fb7`, which recognizes Illumina
  `_R1_001` and `_R2_001` suffixes. The full RNA run reached DESeq2 but its
  small count table could not use the fast QC transformation. `2365aee`
  selects `varianceStabilizingTransformation` when fewer than 1,000 genes
  qualify for `vst()`. Rerunning step 12 reused the counts and completed.
- The first ChIP run, `2026-12-14.local-092220-721176`, reached peak QC before
  all BAM indexes were available. `f3c1fa3` added explicit index dependencies
  and passed actual peak QC on small ATAC and ChIP fixtures starting from
  unindexed BAMs.
- The following ChIP attempt, `2026-12-14.local-095147-020006` on `f3c1fa3`,
  stopped after post-DE while pre-DE peak analysis was still pending. There
  was no recorded exit status. Kernel and systemd journal searches in the
  event window yielded no explanation. After confirming the run had ended,
  Koen unlocked Snakemake. The dry-run scheduled only pre-DE peak analysis
  and its aggregate target. The original project then completed on resume.
- `d2d1955` records the scope identifier at startup and has the outer launcher
  report the exit status if the controller exits before recording it. The launcher
  includes the systemd scope result when it can retrieve it. A regression
  delivered a real `SIGKILL` to a test controller and supplied a simulated
  systemd result. The subsequent fresh Beast ChIP run exited normally.
- At `d2d1955`, the local-execution and memory test suite passed 25 tests on the
  development Mac, with four Linux-specific tests skipped. GitHub Actions
  passed the lightweight Python suite on 3.11, 3.12 and 3.13.
  [Workflow run 50](https://github.com/prangelab/omnomnomics/actions/runs/49253210595)
