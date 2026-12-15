"""Run-scoped monitor data from the Snakemake plan and scheduler."""

import getpass
import json
from pathlib import Path
import re
import subprocess

from omnomnomics.library_manifest import write_stable_text


# Snakemake 7's generic cluster executor reports the ID returned by sbatch.
_SLURM_SUBMISSION = re.compile(
    r"Submitted job (\d+) with external jobid '(?:Submitted batch job )?(\d+)(?:;[^']+)?'\."
)


def rule_steps(workflow_config, master_config, rules, selected_steps):
    steps = {
        rule: master_config[f"{routine}_rule_num"]
        for routine in workflow_config["routines"]
        for rule in workflow_config[routine]
    }
    steps.update(
        run_fastp_se=steps["run_fastp"],
        run_skewer_se=steps["run_skewer"],
        run_fastqc_se=steps["run_fastqc"],
        mark_bam_merged=steps["merge_bam"],
        import_filtered_bam=steps["touchup_bam"],
        chip_input_track=steps["create_wiggles"],
        chip_testing_regions=steps["call_peaks"],
        chip_count_selection_manifest=steps["count_reads"],
        chip_testing_metadata=steps["call_DE_chrom"],
        import_rna_quant=steps["count_reads"],
        create_homer_tagDir=master_config["homer_tagdir_rule_num"],
    )
    steps.update({rule.name: steps["call_peaks"] for rule in rules if rule.name.startswith("idr_")})
    steps["chip_fragments"] = next(
        (steps[rule] for rule in ("call_peaks", "create_wiggles", "count_reads") if steps[rule] in selected_steps),
        steps["call_peaks"],
    )
    return steps


def progress_paths(logfile):
    logfile = Path(logfile)
    return logfile.with_suffix(".monitor.json"), logfile.with_suffix(".monitor.tsv")


def initialize_progress(logfile, public_map, selection, local, homer=False):
    plan_path, events_path = progress_paths(logfile)
    steps = {step: public_map[step] for step in selection}
    if homer:
        steps[17] = 17
    events_path.write_text("")
    write_stable_text(plan_path, json.dumps({
        "steps": steps, "public_numbers": {internal: public for public, internal in public_map.items()},
        "local": local, "jobs": None,
    }))


def start_progress(logfile, dag, rule_steps):
    plan_path, events_path = progress_paths(logfile)
    if not plan_path.is_file():
        return

    from snakemake.logging import logger

    plan = json.loads(plan_path.read_text())
    public_steps = {internal: int(public) for public, internal in plan["steps"].items()}
    needed = set(dag.needrun_jobs())
    jobs = {}
    for job in dag.jobs:
        step = public_steps.get(rule_steps.get(job.rule.name))
        if step is None:
            continue
        if job in needed:
            status = "WAITING"
        elif job.output and all(Path(output).exists() for output in job.output):
            status = "DONE"
        else:
            continue
        jobs[str(dag.jobid(job))] = [step, status]
    plan["jobs"] = jobs
    write_stable_text(plan_path, json.dumps(plan))

    def record(event):
        level = event["level"]
        job_id = str(event.get("jobid", ""))
        status = {"job_finished": "DONE", "job_error": "FAIL"}.get(level)
        external_id = ""
        if level == "job_info" and (plan["local"] or event.get("local")):
            status = "RUNNING"
        if level == "info" and not plan["local"]:
            match = _SLURM_SUBMISSION.fullmatch(event["msg"])
            if match:
                job_id, external_id = match.groups()
                status = "SUBMITTED"
        if status and job_id in jobs:
            append_event(events_path, job_id, status, external_id)

    logger.log_handler.append(record)


def append_event(events_path, job_id, status, external_id=""):
    with events_path.open("ab") as handle:
        handle.write(f"{job_id}\t{status}\t{external_id}\n".encode())


def finish_progress(logfile):
    plan_path, events_path = progress_paths(logfile)
    if plan_path.is_file():
        append_event(events_path, "", "CLOSED")


def slurm_states():
    try:
        result = subprocess.run(
            ["squeue", "--noheader", "--user", getpass.getuser(), "--format", "%i|%T"],
            capture_output=True, text=True, timeout=3, check=True,
        )
    except (OSError, subprocess.SubprocessError):
        return None
    return dict(line.split("|", 1) for line in result.stdout.splitlines() if "|" in line)


def load_progress(logfile):
    plan_path, events_path = progress_paths(logfile)
    try:
        plan = json.loads(plan_path.read_text())
        events = events_path.read_text()
    except FileNotFoundError:
        return None
    jobs = plan["jobs"] or {}
    states = {}
    closed = False
    for line in events.splitlines(keepends=True):
        if line.endswith("\n"):
            job_id, status, external_id = line[:-1].split("\t")
            if status == "CLOSED":
                closed = True
            else:
                states[job_id] = status, external_id
    queue = slurm_states() if not closed and any(status == "SUBMITTED" for status, _ in states.values()) else {}
    rows = {
        int(step): dict(step_num=int(step), total=0, running=0, pending=0, completed=0, failed=0)
        for step in plan["steps"]
    }
    for job_id, (step, initial_status) in jobs.items():
        row = rows[step]
        row["total"] += 1
        status, external_id = states.get(job_id, (initial_status, ""))
        if status == "SUBMITTED":
            if queue is None:
                row["pending"] = "?"
                continue
            status = queue.get(external_id, "WAITING")

        if status in {"RUNNING", "COMPLETING"}:
            row["running"] += 1
        elif status == "PENDING" and row["pending"] != "?":
            row["pending"] += 1
        elif status == "DONE":
            row["completed"] += 1
        elif status == "FAIL":
            row["failed"] += 1

    for row in rows.values():
        if row["failed"]:
            state = "RUNNING/FAIL" if row["running"] else "FAILED"
        elif row["running"]:
            state = "RUNNING"
        elif row["pending"] not in (0, "?"):
            state = "PENDING"
        elif row["total"] and row["completed"] == row["total"]:
            state = "DONE"
        elif plan["jobs"] is not None and not row["total"]:
            state = "SKIPPED"
        elif closed:
            state = "INCOMPLETE"
        else:
            state = "WAITING"
        row["state"] = state
    public_numbers = {int(internal): public for internal, public in plan["public_numbers"].items()}
    return public_numbers, [rows[step] for step in sorted(rows)]
