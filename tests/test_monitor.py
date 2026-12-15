import os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import tempfile
from threading import Barrier
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from omnomnomics import cli, monitor


class Job:
    def __init__(self, jobid, rule, output=()):
        self.jobid = jobid
        self.rule = SimpleNamespace(name=rule)
        self.output = output


class MonitorTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.log = self.root / "omnomnomics.run.test.log"

    def start_plan(self, jobs, needed, steps):
        self.handlers = []
        logging = SimpleNamespace(logger=SimpleNamespace(log_handler=self.handlers))
        dag = SimpleNamespace(jobs=jobs, needrun_jobs=lambda: needed, jobid=lambda job: job.jobid)
        with patch.dict("sys.modules", {"snakemake.logging": logging}):
            monitor.start_progress(self.log, dag, steps)

    def send(self, level, **data):
        self.handlers[0]({"level": level, **data})

    def rows(self):
        return {row["step_num"]: row for row in monitor.load_progress(self.log)[1]}

    def test_selected_steps_are_immediately_visible_with_zero_counters(self):
        for assay, mapping in cli.ASSAY_PUBLIC_INTERNAL_STEP_MAP.items():
            with self.subTest(assay=assay), patch.object(monitor, "slurm_states") as queue:
                monitor.initialize_progress(self.log, mapping, mapping, False)
                rows = self.rows()
                self.assertEqual(list(rows), list(mapping))
                for row in rows.values():
                    self.assertEqual(row["state"], "WAITING")
                    self.assertTrue(all(row[key] == 0 for key in ("total", "running", "pending", "completed", "failed")))
                queue.assert_not_called()

    def test_counts_technical_and_merged_jobs_from_dag_and_tracks_slurm_transitions(self):
        mapping = cli.ASSAY_PUBLIC_INTERNAL_STEP_MAP["RNA"]
        monitor.initialize_progress(self.log, mapping, range(1, 13), False)
        reused = self.root / "reuse.bam"
        reused.touch()
        lanes = [Job(idx, "align") for idx in range(8)]
        merges = [Job(20 + idx, "merge") for idx in range(4)]
        filters = [Job(30 + idx, "filter") for idx in range(4)]
        count = Job(40, "count")
        self.start_plan(lanes + merges + filters + [count, Job(41, "de", [reused])],
                        lanes + merges + filters + [count],
                        {"align": 3, "merge": 4, "filter": 5, "count": 11, "de": 12})
        self.assertEqual([self.rows()[step]["total"] for step in (3, 4, 5, 11, 12)], [8, 4, 4, 1, 1])
        self.assertEqual(self.rows()[12]["completed"], 1)
        self.send("job_info", jobid=0, local=False)
        self.assertEqual(self.rows()[3]["pending"], 0)

        self.send("info", msg="Submitted job 0 with external jobid 'Submitted batch job 102'.")
        self.send("info", msg="Submitted job 1 with external jobid '103;cluster'.")
        with patch.object(monitor, "slurm_states", return_value={"102": "RUNNING", "103": "PENDING", "101": "PENDING"}):
            self.assertEqual((self.rows()[3]["pending"], self.rows()[3]["running"]), (1, 1))
            self.assertEqual(self.rows()[4]["pending"], 0)
        with patch.object(monitor, "slurm_states", return_value=None):
            self.assertEqual(self.rows()[3]["pending"], "?")
        self.send("job_finished", jobid=0)
        self.send("job_error", jobid=1)
        monitor.finish_progress(self.log)
        with patch.object(monitor, "slurm_states") as queue:
            row = self.rows()[3]
            self.assertEqual((row["pending"], row["running"], row["completed"], row["failed"]), (0, 0, 1, 1))
            self.assertEqual(row["state"], "FAILED")
            queue.assert_not_called()

    def test_selective_local_chromatin_progress_uses_public_step_numbers(self):
        mapping = cli.ASSAY_PUBLIC_INTERNAL_STEP_MAP["CHIP"]
        monitor.initialize_progress(self.log, mapping, range(11, 16), True)
        jobs = [Job(1, "qc"), Job(2, "count")]
        self.start_plan(jobs, jobs, {"qc": 13, "count": 11})
        with patch.object(monitor, "slurm_states") as queue:
            self.send("job_info", jobid=1)
            self.send("job_finished", jobid=2)
            self.assertEqual(self.rows()[11]["running"], 1)
            self.assertEqual(self.rows()[13]["state"], "DONE")
            self.assertEqual(self.rows()[15]["state"], "SKIPPED")
            queue.assert_not_called()
        self.log.write_text("2026-12-15 12:00:00: [STEP 13] First message\n")
        step_numbers, _ = monitor.load_progress(self.log)
        self.assertIn("[STEP 11]", cli.load_monitor_tail(self.log, 1, step_numbers)[0])

    def test_concurrent_step_entry_precedes_context_and_is_logged_once(self):
        import fcntl

        snake = (cli.WORKFLOW_ROOT / "Snakefile.smk").read_text()
        source = snake[snake.index("def log_step_entry("):snake.index("def begin_step_sample(")]
        events = []
        scope = {"os": os, "fcntl": fcntl, "logfile": self.log, "log_marker_dir": self.root,
                 "log_it": lambda logfile, message, heading: events.append(message)}
        exec(source, scope)
        barrier = Barrier(8)

        def worker(index):
            barrier.wait(timeout=5)
            scope["log_step_entry"](4, f"sample{index}")
            events.append(f"context{index}")

        with ThreadPoolExecutor(max_workers=8) as pool:
            list(pool.map(worker, range(8)))
        self.assertTrue(events[0].startswith("first sample entered"))
        self.assertTrue(all(event.startswith("context") for event in events[1:]))
