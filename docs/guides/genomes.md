# Genomes and annotations

Omnomnomics stores installed genome resources in a dedicated reference
directory, separate from the software installation and individual experiment
directories. Each assembly uses a normalized layout:

```text
REFERENCE_ROOT/
├── assemblies/
│   └── GRCh38/
│       ├── fasta/genome.fa
│       ├── annotation/genes.gtf
│       ├── hisat2/
│       ├── star/
│       ├── transcriptomes/  # Optional Salmon references and indexes
│       └── aux/
└── motif_databases/
```

Common operations:

```bash
omnomnomics genomes list --species human
omnomnomics genomes installed
omnomnomics genomes install --species mouse
omnomnomics genomes blacklist --assembly GRCh38
omnomnomics genomes motifs
```

`genomes install` normalizes FASTA and GTF locations and prepares the HISAT2
and STAR indexes by default. STAR indexing can require substantially more
memory than HISAT2 indexing. For a new assembly, select both `hisat2` and
`salmon` to prepare their indexes together.

```bash
omnomnomics genomes install --site-config site.yaml --assembly GRCh38 --indexers hisat2 salmon --threads 8
```

Use `--indexers salmon` for a Salmon-only install. Set `rna_quant_prefix` in
the site config or supply `--rna-quant-prefix` for the optional locked RNA
environment. `--dry-run` lists the selected indexes. Index preparation splices
transcripts from the normalized GTF and uses the installed genome as decoys.
Budget separate time and scratch space for this one-time build.

For an existing assembly, add Salmon with `quant-index`.

```bash
omnomnomics genomes quant-index --site-config site.yaml --assembly GRCh38 --threads 8
```

The standalone command also resumes index preparation if it failed after
the assembly was installed. Both entry points use the same reference manifest
and index layout. Subsequent RNA runs reuse the prepared index. See the
[RNA guide](../assays/rna.md#transcript-based-quantification-with-salmon) for
the locked environment and running quantification.

When available, ENCODE blacklist files are cached in the assembly `aux/`
directory. The default JASPAR MEME database is cached once under
`motif_databases/`; use `genomes motifs --force` to refresh it. For strict
reproducibility, set an explicit MEME-format motif database in the workflow
configuration.
