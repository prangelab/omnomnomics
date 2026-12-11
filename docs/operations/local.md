# Local execution

The local executor runs Snakemake in the foreground on a Linux x86-64 host.
Use the Linux pipeline environment and configure the reference assemblies for
the machine. The same assay commands, step selection, inputs, and output
layout are available with both executors.

## Select the executor

`--execution auto` selects Slurm when `sbatch` is on `PATH`. Otherwise it
selects local execution. `--execution local` explicitly selects the current
host. `--execution slurm` explicitly selects Slurm and requires `sbatch`.
A Slurm submission failure ends the command with an error.

```bash
omnomnomics rna -i "/data/project A" -g GRCh38 -j 5-6 \
  --execution local --local-cores 12 --local-memory 48GiB \
  --local-max-parallel-jobs 2 --dry-run
```

Run the same command without `--dry-run` to execute the selected steps.
A dry-run reports the jobs and their resource estimates. Omnomnomics also
checks the DAG before a real run, including before selective output cleanup.
The project receives a resolved configuration and plan logs for each attempt.

## Set resource limits

| Option | Meaning |
| --- | --- |
| `--local-cores` | Total threads assigned to concurrent Snakemake jobs |
| `--local-memory` | Total budget in `MiB` or `GiB`, including controller overhead |
| `--local-max-parallel-jobs` | Maximum concurrent Snakemake jobs. Defaults to one. |
| `--local-limits strict` | Verify CPU and memory limits on a dedicated Linux cgroup before starting. This is the default. |
| `--local-limits planned` | Enforce reservations in the Snakemake scheduler. Actual process usage can differ. |

CPU and memory budgets are required in the CLI or site YAML. An explicit local
flag is an error whenever the effective executor is Slurm, including in
`auto` and during a dry-run. Site YAML can hold defaults for both executors.
CLI values take precedence. Slurm uses its existing site settings and local
execution uses the `local` mapping.

```yaml
## Omnomnomics pipeline config ##
execution: auto
genome_assembly_dir: /data/genomes
local:
  cores: 12
  memory: 48GiB
  max_parallel_jobs: 2
  limits: strict
```

For unusually large samples, a site can set `local.step_memory_mib` to a
mapping of internal step number to estimated per-job MiB. The dry-run and
workflow command identify the affected rule and requested memory. Refer to
the workflow configuration for internal step numbering. STAR also derives
a minimum estimate from the index files. Controller overhead reserves one
eighth of the total memory or 512 MiB, whichever is greater.

`strict` uses `systemd-run --user` and needs a working user manager with
delegated cgroup v2 CPU and memory controllers. The scope covers the
Omnomnomics CLI, Snakemake, and its tools, with swap disabled for its processes.
An OOM kill fails the run. Each run has its own budget. A shared limit across
several projects belongs on their common systemd parent slice.

## Monitor and stop a run

The analysis terminal stays occupied until the run ends. To open the step and
sample view, start the monitor in a second terminal or SSH session.

```bash
omnomnomics monitor -i "/data/project A"
```

Close the monitor to return to its shell. To interrupt the workflow and its
workers, press Ctrl-C in the analysis terminal. Start the same assay command
again to reuse completed outputs and rerun incomplete work. Keep runs for the
same project sequential. For a long remote run, use a persistent terminal
session such as `tmux`.

The local controller log is written to `run_logs/controller.*.local-*.out`.
The Omnomnomics run log records the selected budget, controller log path, and
exit status. The dry-run logs have a separate filename and the monitor follows
the latest execution log.
