# RNA-seq

RNA runs default to HISAT2 mapping, keep duplicate reads, use MAPQ 15 filtering,
and create separate plus- and minus-strand BigWigs.

```bash
omnomnomics rna \
  -i EXPERIMENT \
  -g GRCh38 \
  -m metadata.tsv \
  --sample-name genotype,stim,donor,replicate \
  --sample-type genotype,stim \
  --de-columns genotype,stim \
  --de-block donor
```

The default full workflow runs through step 12:

1. preprocessing and alignment (steps 1-4)
2. filtered BAMs and alignment QC (steps 5-7)
3. stranded BigWigs and hubs (steps 8-10)
4. featureCounts table (step 11)
5. DESeq2 analysis (step 12)

STAR and STAR-TE are available with `-M`. STAR-TE is a lab-specific STAR preset
that permits up to 100 alignments per read (`--outFilterMultimapNmax 100` and
`--winAnchorMultimapNmax 100`) so repetitive-element reads are retained for
compatible downstream methods. It does not quantify transposable elements by
itself, and most conventional gene-level RNA-seq analyses should use HISAT2 or
standard STAR instead.

Use `--remove-duplicates` only when the experimental design specifically
requires duplicate removal; retaining RNA duplicates is the assay-aware default.

For storage-constrained projects, `--retention-policy pruned` preserves reusable
filtered BAMs while removing bulky upstream intermediates after they are safe to
delete.

## Transcript-based quantification with Salmon

With the optional Linux x86-64 environment, select `-M salmon` to quantify
annotated transcripts and run gene-level DE. The full plan is steps
`1-3,11-12`. Trimming and FastQC work per technical unit. Step 3 quantifies
all lanes of each biological sample together, using the sample identities
from `-m` and `--sample-name`. Step 11 aggregates to genes with tximport.
Step 12 imports the saved counts and effective lengths into DESeq2.

Create the locked optional component from the repository root and set
`rna_quant_prefix` to the new absolute prefix in your site configuration.
The installer uses `python3` to verify the installed archive inventory.

```bash
bash scripts/create_locked_environment.sh rna-quant /path/to/omnomnomics-rna-quant
omnomnomics genomes quant-index --site-config site.yaml --assembly GRCh38 --threads 4
omnomnomics rna -i EXPERIMENT -g GRCh38 -m metadata.tsv --sample-name sample \
  --de-columns condition --site-config site.yaml -M salmon -j auto --dry-run
```

Use `genomes quant-index` for an existing assembly. For a fresh install,
include `salmon` in [`genomes install --indexers`](../guides/genomes.md).
Both use the installed genome FASTA and GTF. With `quant-index`, a provider
transcript FASTA can be selected with `--transcripts` and
`--annotation-release`. If several indexes exist, pass the desired
`reference.json` with `--salmon-reference`. On Slurm, run index preparation
as its own batch job.

`-j 3` starts with trimmed FASTQ, `-j 11` with completed sample quants and
their reference, and `-j 12` with the saved tximport bundle. Supply the
same biological identities for those stages. The quantification route
produces no genome BAMs, BigWigs or hubs. Its first release is for
conventional fragmented bulk RNA. Set `--salmon-library-type` explicitly
when the library protocol is known. See the [design and acceptance plan](../development/rna-transcript-quantification-plan.md).
