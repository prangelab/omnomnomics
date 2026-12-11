import contextlib
import io
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from threading import Event
from unittest.mock import patch

from omnomnomics import local_execution as local
from omnomnomics import local_memory


class LocalMemoryWatchTests(unittest.TestCase):
    def controller_memory_mib(self):
        memory, _ = local_memory.proportional_memory(local_memory.read_process(os.getpid()))
        return (memory + local.MIB - 1) // local.MIB

    def test_session_and_detached_descendants_are_counted(self):
        def stat(root, pid, parent, group, session):
            fields = ["S"] + ["0"] * 21
            fields[1:4] = map(str, (parent, group, session))
            fields[19] = str(pid)
            fields[21] = "1024"
            (root / str(pid)).mkdir(exist_ok=True)
            (root / str(pid) / "stat").write_text(f"{pid} (test process)) {' '.join(fields)}\n")

        with tempfile.TemporaryDirectory() as temporary, patch.object(local_memory, "PROC_ROOT", Path(temporary)):
            root = Path(temporary)
            stat(root, 100, 2, 100, 100)
            stat(root, 101, 100, 101, 101)
            stat(root, 102, 101, 101, 101)
            stat(root, 901, 2, 901, 901)
            tree = local_memory.WorkflowProcesses(100)
            self.assertEqual({process.pid for process in tree.members()}, {100, 101, 102})
            stat(root, 101, 1, 101, 101)
            self.assertEqual({process.pid for process in tree.members()}, {100, 101, 102})

    def test_proportional_memory_avoids_stopping_on_shared_pages(self):
        watcher = local_memory.MemoryWatch(64)
        sample = local_memory.ProcessMemory(100, 2, 100, 100, 10, 78 * local.MIB)
        done = Event()
        with patch.object(local_memory, "read_process", return_value=None), \
             patch.object(local_memory.WorkflowProcesses, "members", return_value=[sample]), \
             patch.object(local_memory, "proportional_memory", return_value=(32 * local.MIB, False)), \
             patch.object(done, "wait", side_effect=lambda _: done.set()):
            watcher.watch(100, done)
        self.assertEqual(watcher.peak_rss, 78 * local.MIB)
        self.assertIsNone(watcher.failure)

    def test_proportional_memory_falls_back_to_rss_when_unreadable(self):
        sample = local_memory.ProcessMemory(100, 2, 100, 100, 10, 78 * local.MIB)
        with tempfile.TemporaryDirectory() as temporary, patch.object(local_memory, "PROC_ROOT", Path(temporary)):
            self.assertEqual(local_memory.proportional_memory(sample), (sample.rss, True))
            process = Path(temporary) / str(sample.pid)
            process.mkdir()
            (process / "smaps_rollup").write_text("Rss: 79872 kB\nPss: 65536 kB\n")
            self.assertEqual(local_memory.proportional_memory(sample), (64 * local.MIB, False))

    def test_exceeding_limit_interrupts_the_subprocess(self):
        def members(tree):
            if marker.exists():
                return [local_memory.ProcessMemory(tree.leader, os.getpid(), tree.leader, tree.leader,
                                                    1, 96 * local.MIB)]
            return []

        worker = (
            "from pathlib import Path; import time; "
            "Path('active').touch(); time.sleep(20); Path('complete').touch()"
        )
        with tempfile.TemporaryDirectory() as temporary:
            marker = Path(temporary) / "active"
            watcher = local_memory.MemoryWatch(64)
            with patch.object(local_memory.WorkflowProcesses, "members", lambda tree: members(tree)), \
                 patch.object(local_memory, "read_process", return_value=None), \
                 patch.object(local_memory, "proportional_memory", return_value=(96 * local.MIB, False)), \
                 contextlib.redirect_stdout(io.StringIO()):
                code = local.run_process([sys.executable, "-c", worker], cwd=temporary, log=io.StringIO(),
                                         memory_watch=watcher)
            self.assertEqual(code, 1)
            self.assertIn("stopped the run at 96.0 MiB", watcher.failure)
            self.assertTrue(marker.exists())
            self.assertFalse((Path(temporary) / "complete").exists())

    @unittest.skipUnless(sys.platform.startswith("linux"), "Requires Linux /proc")
    def test_native_watchdog_spares_unrelated_processes(self):
        allocating_worker = ('from pathlib import Path; import os, time; '
                             'data = bytearray(b"x") * (112 * 1024**2); '
                             'Path("worker.pid").write_text(str(os.getpid())); time.sleep(20)')
        with tempfile.TemporaryDirectory() as temporary:
            project = Path(temporary)
            (project / "worker.py").write_text(allocating_worker)
            (project / "controller.py").write_text(
                "import subprocess, sys\n"
                "worker = subprocess.Popen([sys.executable, 'worker.py'], start_new_session=True)\n"
                "sys.exit(worker.wait())\n"
            )
            unrelated = [sys.executable, "-c", "import time; time.sleep(30)"]
            with subprocess.Popen(unrelated, start_new_session=True) as other:
                try:
                    watcher = local_memory.MemoryWatch(self.controller_memory_mib() + 64)
                    with contextlib.redirect_stdout(io.StringIO()):
                        result = local.run_process([sys.executable, "controller.py"], cwd=project,
                                                   log=io.StringIO(), memory_watch=watcher)
                    self.assertEqual(result, 1)
                    self.assertIn("watchdog stopped the run", watcher.failure or "")
                    worker_pid = int((project / "worker.pid").read_text())
                    self.assertIsNone(local_memory.read_process(worker_pid))
                    self.assertIsNone(other.poll())
                finally:
                    other.terminate()

    @unittest.skipUnless(sys.platform.startswith("linux") and shutil.which("snakemake"),
                         "Requires Linux /proc and Snakemake")
    def test_memory_abort_releases_snakemake_for_resume(self):
        with tempfile.TemporaryDirectory() as temporary:
            project = Path(temporary)
            (project / "Snakefile").write_text(
                'rule all:\n    input: "result"\n\n'
                'rule prepare:\n    output: "prepared"\n    shell: "touch {output}"\n\n'
                'rule allocate:\n    input: "prepared"\n    output: "result"\n'
                f'    shell: "{sys.executable} worker.py"\n'
            )
            (project / "worker.py").write_text(
                'import os, time\nfrom pathlib import Path\n'
                'if os.environ["OMNOM_TEST_ALLOCATE"] == "1":\n'
                '    Path("result").write_text("partial")\n'
                '    allocated = bytearray(b"x") * (192 * 1024**2)\n'
                '    Path("worker.pid").write_text(str(os.getpid()))\n'
                '    time.sleep(30)\n'
                'Path("result").write_text("complete")\n'
            )
            command = [sys.executable, "-m", "snakemake", "--profile", "none", "--cores", "1",
                       "--scheduler", "greedy", "--rerun-incomplete", "--rerun-triggers", "mtime"]
            env = dict(os.environ, OMNOM_TEST_ALLOCATE="1")
            limit_mib = self.controller_memory_mib() + 128
            watcher = local_memory.MemoryWatch(limit_mib)
            messages = io.StringIO()
            with contextlib.redirect_stdout(io.StringIO()):
                code = local.run_process(command, cwd=project, env=env, log=messages, memory_watch=watcher)
            self.assertEqual(code, 1, messages.getvalue())
            self.assertIsNotNone(watcher.failure, messages.getvalue())
            worker_pid = int((project / "worker.pid").read_text())
            self.assertIsNone(local_memory.read_process(worker_pid))
            if (project / "result").exists():
                self.assertEqual((project / "result").read_text(), "partial")
            self.assertEqual(list((project / ".snakemake/locks").glob("*.lock")), [])
            original_mtime = (project / "prepared").stat().st_mtime_ns
            env["OMNOM_TEST_ALLOCATE"] = "0"
            with contextlib.redirect_stdout(io.StringIO()):
                code = local.run_process(command, cwd=project, env=env, log=messages,
                                         memory_watch=local_memory.MemoryWatch(limit_mib))
            self.assertEqual(code, 0, messages.getvalue())
            self.assertEqual((project / "result").read_text(), "complete")
            self.assertEqual((project / "prepared").stat().st_mtime_ns, original_mtime)
