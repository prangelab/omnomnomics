# Monitoring and logs

Start the terminal monitor with:

```bash
omnomnomics monitor -i EXPERIMENT
```

The step table shows every selected public step as soon as the run is submitted.
`TOTAL` comes from the Snakemake job plan and includes reusable outputs.
The units depend on the step: trimming and alignment can count technical
read units, whereas BAM merging and filtering count biological samples.
Aggregate and split-rule stages show their own jobs.

`WAITING` covers planned work that has yet to start or enter a queue.
`PEND` counts only submitted jobs currently pending in Slurm. A question
mark means the monitor could not read the queue for an outstanding job.
Local execution has no Slurm queue. `SKIPPED` means the step had no jobs
in the plan. A later step may start for one sample while earlier jobs for
other samples are still running.

For a local workflow, open the monitor in a second terminal while the
analysis runs in the foreground of the first one.

## Provenance locations

| Location | Content |
| --- | --- |
| `run_logs/omnomnomics.run.*.log` | run settings, stage events, cleanup decisions, and final status |
| `run_logs/*.monitor.json` and `*.monitor.tsv` | per-run job plan and progress events |
| `run_logs/steps/` | step summaries, commands, and notes |
| `run_logs/*.tools.log` | tool versions and tool-provenance records |
| `run_configs/` | resolved run configuration and controller script |
| `run_logs/controller.*.local-*.out` | local controller and worker output |
| `slurm_logs/controller/` | Snakemake controller output |
| `slurm_logs/<rule>/` | rule-specific worker output and exceptions |
| `.snakemake/log/` | native Snakemake execution log |

When the monitor shows a failed step, inspect the corresponding worker log.
For local runs, the controller log contains the rule output and exceptions.
For Slurm runs, it identifies the failed rule and external job ID.
