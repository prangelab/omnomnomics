# Quickstart

## Prepare the project

Place one assay in an experiment directory. Raw reads belong in `FASTQ/`:

```text
experiment/
└── FASTQ/
    ├── sample_A_L001_R1_001.fastq.gz
    ├── sample_A_L001_R2_001.fastq.gz
    ├── sample_B_L001_R1_001.fastq.gz
    └── sample_B_L001_R2_001.fastq.gz
```

Use one consistent field separator in filenames. Metadata is recommended for
any grouping or differential analysis.

## Validate

```bash
micromamba activate omnomnomics
omnomnomics rna -i /path/to/experiment -g GRCh38 --dry-run
```

Replace `rna` with `atac` or `chip` as appropriate. A dry run validates inputs,
resolves configuration, and builds the Snakemake DAG without running its jobs.

The default executor uses Slurm when `sbatch` is on `PATH` and runs locally
otherwise. To select local execution on Linux x86-64, add `--execution local`
and set CPU and memory budgets for both the dry run and the real run. For
example, use `--local-cores 12 --local-memory 48GiB` on a host with those
resources available. You can also set both budgets in the
[site configuration](../operations/local.md#set-resource-limits).

## Run

```bash
omnomnomics rna \
  -i /path/to/experiment \
  -g GRCh38 \
  -j all \
  --retention-policy pruned \
  --max-project-size 300G
```

On Slurm, run the command from the login shell. Omnomnomics submits a
controller job that dispatches the rule jobs. In local mode, Snakemake runs
in the foreground.

## Monitor

```bash
omnomnomics monitor -i /path/to/experiment
```

The monitor reports workflow step states and recent pipeline log lines. For
local execution, open it in a second terminal and check the controller log in
`run_logs/` for rule errors. On Slurm, see `slurm_logs/<rule>/`. The
[monitoring guide](../operations/monitoring.md) lists the available logs.

## Resume or rerun

By default, Snakemake reuses valid outputs. Select a later stage range to resume:

```bash
omnomnomics rna -i /path/to/experiment -g GRCh38 -j 5-12
```

Use `--rerun-selected-steps` only when those selected outputs must be rebuilt.
It is not required after an ordinary interrupted run.
