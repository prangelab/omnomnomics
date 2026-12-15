import contextlib
import io
import os
import random
import shutil
import signal
import subprocess
import sys
import tempfile
import time
import unittest
from pathlib import Path
from unittest.mock import patch

import yaml

from omnomnomics import cli
from omnomnomics import local_execution as local
from test_chip_inputs import LibraryFixture


class ExecutionSelectionTests(unittest.TestCase):
    def test_auto_with_sbatch_ignores_local_site_settings(self):
        args = cli.parse_arguments(["-i", "test"])
        with patch.object(local.shutil, "which", return_value="/test/sbatch"):
            self.assertEqual(local.select_execution(args, {"local": {"cores": 1}}), ("auto", "slurm", None))
        site = {"partition": "test", "default_runtime": 30, "max_nodes": 2, "cores_per_node": 32}
        self.assertEqual(cli.slurm_snakemake_args(site, cli.WORKFLOW_ROOT),
                         cli.slurm_snakemake_args(dict(site, local={"cores": 1}), cli.WORKFLOW_ROOT))

    def test_all_local_flags_rejected_before_slurm_side_effects(self):
        cases = {"--local-cores": "1", "--local-memory": "8GiB",
                 "--local-max-parallel-jobs": "1", "--local-limits": "planned"}
        with tempfile.TemporaryDirectory() as temporary:
            for mode in ("auto", "slurm"):
                for flag, value in cases.items():
                    with self.subTest(mode=mode, flag=flag):
                        args = ["omnomnomics", "rna", "-i", temporary, "--execution", mode, "--dry-run", flag, value]
                        with patch("sys.argv", args), patch.object(local.shutil, "which", return_value="/test/sbatch"), \
                             patch.object(cli.subprocess, "run") as dispatch, contextlib.redirect_stderr(io.StringIO()) as err:
                            with self.assertRaises(SystemExit) as result:
                                cli.main()
                        self.assertEqual(result.exception.code, 1)
                        self.assertIn(flag, err.getvalue())
                        dispatch.assert_not_called()
                        self.assertEqual(list(Path(temporary).iterdir()), [])

    def test_auto_selects_local_and_explicit_local_overrides_sbatch(self):
        for mode, sbatch in (("auto", None), ("local", "/test/sbatch")):
            with self.subTest(mode=mode):
                args = cli.parse_arguments(["--execution", mode, "--local-cores", "2"])
                with patch.object(local.shutil, "which", return_value=sbatch), \
                     patch.object(local.platform, "system", return_value="Linux"), \
                     patch.object(local.platform, "machine", return_value="x86_64"), \
                     patch.object(local.os, "sched_getaffinity", create=True, return_value=set(range(4))):
                    requested, execution, budget = local.select_execution(
                        args, {"local": {"cores": 1, "memory": "8GiB"}})
                self.assertEqual((requested, execution), (mode, "local"))
                self.assertEqual((budget.cores, budget.memory_mib, budget.jobs, budget.limits), (2, 8192, 1, "auto"))

    def test_linux_arm_and_macos_are_rejected_after_local_selection(self):
        args = cli.parse_arguments(["--execution", "local"])
        for system, machine in (("Linux", "aarch64"), ("Darwin", "arm64")):
            with self.subTest(system=system), patch.object(local.platform, "system", return_value=system), \
                 patch.object(local.platform, "machine", return_value=machine):
                with self.assertRaisesRegex(local.ExecutionError, "Linux x86-64"):
                    local.select_execution(args, {})

    def test_project_lock_blocks_a_second_writer(self):
        with tempfile.TemporaryDirectory() as temporary:
            self.assertFalse(local.project_locked(temporary))
            with local.project_lock(temporary):
                self.assertTrue(local.project_locked(temporary))
                with self.assertRaises(local.ExecutionError), local.project_lock(temporary):
                    self.fail("A second writer acquired the project")
            self.assertFalse(local.project_locked(temporary))

    def test_scope_verifies_ram_with_or_without_swap_limiting(self):
        budget = local.LocalBudget(2, 8192, 1, "strict", {})
        with tempfile.TemporaryDirectory() as temporary:
            group = Path(temporary) / "test.scope"
            group.mkdir()
            (group / "memory.max").write_text(str(8192 * local.MIB))
            (group / "memory.swap.max").write_text("0")
            (group / "cgroup.controllers").write_text("memory pids")
            with patch.object(local, "scope_cgroup", return_value=group):
                self.assertEqual(local.verify_scope(group.name, budget), group)
                self.assertEqual(local.scope_swap_policy(), "scope swap limit: 0 MiB")
                (group / "memory.swap.max").write_text("max")
                self.assertEqual(local.verify_scope(group.name, budget), group)
                self.assertEqual(local.scope_swap_policy(), "swap managed by the host")
                (group / "memory.swap.max").unlink()
                self.assertEqual(local.verify_scope(group.name, budget), group)
                self.assertEqual(local.scope_swap_policy(), "swap managed by the host")

    def test_strict_scope_reports_a_missing_ram_attribute(self):
        budget = local.LocalBudget(2, 8192, 1, "strict", {})
        with tempfile.TemporaryDirectory() as temporary:
            group = Path(temporary) / "test.scope"
            group.mkdir()
            with patch.object(local, "scope_cgroup", return_value=group):
                with self.assertRaisesRegex(local.MemoryScopeUnavailable, r"memory\.max is missing"):
                    local.verify_scope(group.name, budget)

    def test_affinity_uses_only_cpus_already_available(self):
        with patch.object(local.os, "sched_getaffinity", create=True, side_effect=[{3, 5, 9}, {3, 5}]), \
             patch.object(local.os, "sched_setaffinity", create=True) as apply:
            local.limit_cpu_affinity(2)
        apply.assert_called_once_with(0, {3, 5})

    @unittest.skipUnless(hasattr(os, "sched_setaffinity"), "Requires Linux CPU affinity")
    def test_affinity_is_inherited_by_a_worker(self):
        env = dict(os.environ, PYTHONPATH=str(cli.PACKAGE_ROOT.parent))
        wrapper = (
            "import os, subprocess, sys; from omnomnomics.local_execution import limit_cpu_affinity; "
            "limit_cpu_affinity(1); assert len(os.sched_getaffinity(0)) == 1; "
            "subprocess.run([sys.executable, '-c', "
            "'import os, sys; assert os.sched_getaffinity(0) == {int(sys.argv[1])}', "
            "str(next(iter(os.sched_getaffinity(0))))], check=True)"
        )
        subprocess.run([sys.executable, "-c", wrapper], env=env, check=True, timeout=15)

    def test_auto_falls_back_only_on_scope_startup_failure(self):
        for limits, state, exit_code, expected in (
            ("auto", None, 1, None),
            ("auto", "unavailable", 1, None),
            ("auto", "starting", 1, 1),
            ("auto", "verified", 1, 1),
            ("auto", None, 130, 130),
            ("strict", "unavailable", 1, 1),
        ):
            with self.subTest(limits=limits, state=state, exit_code=exit_code):
                def run(command, *, env):
                    self.assertFalse(any("CPUQuota=" in argument for argument in command))
                    if state is not None:
                        Path(env[local.SCOPE_STATE_ENV]).write_text(state)
                    return exit_code

                budget = local.LocalBudget(2, 8192, 1, limits, {})
                with patch.object(local.shutil, "which", side_effect=lambda name: f"/test/{name}"), \
                     patch.object(local, "run_process", side_effect=run), patch.object(local.subprocess, "run"), \
                     contextlib.redirect_stderr(io.StringIO()) as stderr:
                    self.assertEqual(local.enter_scope(budget, ["rna"]), expected)
                self.assertEqual("Using Snakemake reservations and a memory watchdog" in stderr.getvalue(), expected is None)

    def test_swap_property_rejection_retries_with_hard_ram_limit(self):
        budget = local.LocalBudget(2, 8192, 1, "strict", {})

        def run(command, *, env):
            self.assertIn(f"--property=MemoryMax={8192 * local.MIB}", command)
            if "--property=MemorySwapMax=0" in command:
                return 1
            Path(env[local.SCOPE_STATE_ENV]).write_text("verified")
            return 0

        with patch.object(local.shutil, "which", side_effect=lambda name: f"/test/{name}"), \
             patch.object(local, "run_process", side_effect=run) as launch, patch.object(local.subprocess, "run"):
            self.assertEqual(local.enter_scope(budget, ["rna"]), 0)
        self.assertEqual(launch.call_count, 2)

    def test_scope_launcher_reports_killed_controller_before_stopping_scope(self):
        budget = local.LocalBudget(2, 8192, 1, "strict", {})
        with tempfile.TemporaryDirectory() as temporary:
            run_log = Path(temporary) / "run.log"
            run_log.touch()
            real_run_process = local.run_process
            child = (
                "import os, signal, sys; from pathlib import Path; "
                "state = Path(os.environ['OMNOMNOMICS_LOCAL_SCOPE_STATE']); "
                "state.write_text('verified'); state.with_name('run-log').write_text(sys.argv[1]); "
                "os.kill(os.getpid(), signal.SIGKILL)"
            )

            def run_scope(_command, *, env):
                return real_run_process([sys.executable, "-c", child, str(run_log)], env=env)

            result = subprocess.CompletedProcess([], 0, stdout="oom-kill\n")
            with patch.object(local, "run_process", side_effect=run_scope), \
                 patch.object(local.subprocess, "run", return_value=result) as systemctl, \
                 contextlib.redirect_stderr(io.StringIO()) as stderr:
                code, status = local.launch_scope("systemd-run", "systemctl", budget, ["rna"], [])
            self.assertEqual((code, status), (137, "verified"))
            show, stop = [call.args[0] for call in systemctl.call_args_list]
            self.assertEqual(show[2:-1], ["show", "--property=Result", "--value"])
            self.assertEqual(stop, ["systemctl", "--user", "stop", show[-1]])
            self.assertIn(f"{show[-1]} exited with code 137", run_log.read_text())
            self.assertIn("systemd scope result: oom-kill", run_log.read_text())
            self.assertEqual(stderr.getvalue(), run_log.read_text())

    def test_scoped_workflow_registers_and_records_normal_exit(self):
        budget = local.LocalBudget(2, 8192, 1, "strict", {})
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            state = root / "scope-state"
            state.write_text("verified")
            run_log = root / "run_logs/run.log"
            run_log.parent.mkdir()
            env = {local.SCOPE_ENV: "test.scope", local.SCOPE_STATE_ENV: str(state), "TMPDIR": str(root)}
            with patch.dict(os.environ, env), patch.object(local.os, "sched_getaffinity", create=True, return_value={0, 1}), \
                 patch.object(cli, "oom_kills", return_value=0), patch.object(cli, "scope_swap_policy", return_value="test"), \
                 contextlib.redirect_stdout(io.StringIO()):
                result = cli.run_local_workflow([sys.executable, "-c", "pass"], str(root), "test", run_log, budget, None)
            self.assertEqual(result, 0)
            self.assertEqual(state.read_text(), "finished")
            self.assertEqual(state.with_name("run-log").read_text(), str(run_log.resolve()))
            self.assertIn("Local memory scope: test.scope", run_log.read_text())
            self.assertIn("Local dry-run completed (exit code 0).", run_log.read_text())

    def test_missing_systemd_requires_explicit_strict_to_fail(self):
        with patch.object(local.shutil, "which", return_value=None), contextlib.redirect_stderr(io.StringIO()):
            self.assertIsNone(local.enter_scope(local.LocalBudget(2, 8192, 1, "auto", {}), ["rna"]))
            with self.assertRaisesRegex(local.ExecutionError, "requires systemd-run"):
                local.enter_scope(local.LocalBudget(2, 8192, 1, "strict", {}), ["rna"])

    def test_interrupt_stops_a_child_that_ignores_sigint(self):
        worker = (
            "import pathlib, signal, time; "
            "signal.signal(signal.SIGINT, signal.SIG_IGN); "
            "path = pathlib.Path('heartbeat'); "
            "\nwhile True:\n    path.write_text(str(time.monotonic())); time.sleep(0.02)\n"
        )
        controller = (
            "import sys; from omnomnomics.local_execution import run_process; "
            "sys.exit(run_process([sys.executable, '-c', sys.argv[1]]))"
        )
        with tempfile.TemporaryDirectory() as temporary:
            heartbeat = Path(temporary) / "heartbeat"
            env = dict(os.environ, PYTHONPATH=str(cli.PACKAGE_ROOT.parent))
            with subprocess.Popen([sys.executable, "-c", controller, worker], cwd=temporary, env=env) as process:
                try:
                    deadline = time.monotonic() + 10
                    while not heartbeat.exists() and process.poll() is None and time.monotonic() < deadline:
                        time.sleep(0.02)
                    self.assertTrue(heartbeat.exists())
                    process.send_signal(signal.SIGINT)
                    self.assertEqual(process.wait(timeout=10), 130)
                    value = heartbeat.read_text()
                    time.sleep(0.12)
                    self.assertEqual(heartbeat.read_text(), value)
                finally:
                    if process.poll() is None:
                        process.terminate()


@unittest.skipUnless(shutil.which("snakemake"), "Requires Snakemake")
class LocalSchedulerTests(unittest.TestCase):
    def test_cores_memory_and_job_slots_limit_concurrency_independently(self):
        snakefile = '''
rule all:
    input: expand("done.{sample}", sample=range(3))

rule sample:
    output: "done.{sample}"
    threads: 2
    resources: mem_mb=1024
    shell: "python job.py {output}"
'''
        worker = r'''
import sys, time
from pathlib import Path
with open("events", "a") as out:
    out.write("+\n")
time.sleep(0.5)
with open("events", "a") as out:
    out.write("-\n")
Path(sys.argv[1]).touch()
'''
        for cores, memory, jobs, expected in ((2, 8192, 3, 1), (6, 2048, 3, 1), (6, 8192, 2, 2)):
            with self.subTest(cores=cores, memory=memory, jobs=jobs), tempfile.TemporaryDirectory() as temporary:
                project = Path(temporary)
                (project / "Snakefile").write_text(snakefile)
                (project / "job.py").write_text(worker)
                budget = local.LocalBudget(cores, memory, jobs, "planned", {})
                command = [sys.executable, "-m", "snakemake", *budget.snakemake_args()]
                result = subprocess.run(command, cwd=project, stdout=subprocess.PIPE,
                                        stderr=subprocess.STDOUT, text=True, timeout=30)
                self.assertEqual(result.returncode, 0, result.stdout)
                running = peak = 0
                for event in (project / "events").read_text().splitlines():
                    running += 1 if event == "+" else -1
                    peak = max(peak, running)
                self.assertEqual((peak, running), (expected, 0))


@unittest.skipUnless(shutil.which("samtools") and shutil.which("snakemake"), "Requires the pipeline environment")
class LocalWorkflowTests(LibraryFixture):
    def invoke_assay(self, assay, steps, *extra, memory="8GiB", limits="planned", expected_status=0):
        site = self.root / "local site.yaml"
        site.write_text("## Omnomnomics pipeline config ##\n" + yaml.safe_dump(
            {"genome_assembly_dir": str(self.assembly)}))
        arguments = [
            assay, "-i", str(self.project), "-g", "test", "-j", steps,
            "--site-config", str(site), "--no-multiqc", "--execution", "local",
            "--local-cores", "2", "--local-memory", memory, "--local-max-parallel-jobs", "2",
            "--local-limits", limits, *extra,
        ]
        env = dict(os.environ, SNAKEMAKE_PROFILE="profile-must-be-ignored",
                   SLURM_JOB_ID="fake", PYTHONPATH=str(cli.PACKAGE_ROOT.parent))
        if (local.platform.system(), local.platform.machine()) == ("Linux", "x86_64"):
            command = [sys.executable, "-m", "omnomnomics.cli", *arguments]
        else:
            # Exercise the portable code and pinned DAG on the development host.
            wrapper = (
                "from unittest.mock import patch; from pathlib import Path; from omnomnomics import cli; "
                "p1=patch('platform.system',return_value='Linux'); p1.start(); "
                "p2=patch('platform.machine',return_value='x86_64'); p2.start(); "
                "p3=patch('os.sched_getaffinity',create=True,return_value={0,1}); p3.start(); "
                "p4=patch('omnomnomics.local_memory.PROC_ROOT',Path('.')); p4.start(); "
                "cli.main()"
            )
            command = [sys.executable, "-c", wrapper, *arguments]
        result = subprocess.run(command, cwd=self.root, env=env, text=True, timeout=90,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        self.assertEqual(result.returncode, expected_status, result.stdout)
        return result.stdout

    def test_rna_and_atac_index_real_bam_in_a_project_path_with_spaces(self):
        self.project = self.root / "project with spaces"
        self.project.mkdir()
        for assay in ("rna", "atac"):
            with self.subTest(assay=assay):
                source = self.bam(f"{assay}.sorted.dups_marked.filtered.bam", folder="filtered_BAM")
                original = source.read_bytes()
                result = self.invoke_assay(assay, "6")
                self.assertIn("Local plan validated", result)
                self.assertTrue(Path(f"{source}.bai").is_file())
                self.assertEqual(source.read_bytes(), original)
                self.assertFalse((self.project / "slurm_logs").exists())
                self.assertIn("Nothing to be done", self.invoke_assay(assay, "6", "--dry-run"))
                self.assertNotIn(".dry-run.", cli.find_latest_run_log(self.project).name)

    @unittest.skipUnless(shutil.which("bedtools"), "Requires bedtools for peak QC")
    def test_selective_peak_qc_indexes_filtered_bams_before_frip(self):
        annotation = self.assembly / "test/annotation"
        annotation.mkdir()
        (annotation / "genes.gtf").write_text(
            'chr1\tfixture\tgene\t101\t300\t.\t+\t.\tgene_id "g1"; gene_name "G1";\n'
        )
        for assay, suffix in (("atac", ".sorted.dups_marked.filtered.bam"), ("chip", ".filtered.bam")):
            with self.subTest(assay=assay):
                self.project = self.root / assay
                self.project.mkdir()
                source = self.bam(f"sample{suffix}", folder="filtered_BAM")
                original_bam = source.read_bytes()
                index = Path(f"{source}.bai")
                self.assertFalse(index.exists())
                peak_dir = self.project / "peak_calling"
                peak_dir.mkdir()
                for name in ("all_groups.merged_peaks.bed", "A.MACS3.optimized.bed"):
                    (peak_dir / name).write_text("chr1\t100\t270\n")
                metadata = self.project / "metadata.tsv"
                metadata.write_text("filename\tlibrary\tcondition\trole\nsample\tsample\tA\tchip\n")
                self.invoke_assay(
                    assay, "11", "-m", str(metadata), "--sample-name", "library", "--sample-type", "condition",
                    "--spp-gate", "none", "--rerun-selected-steps", memory="12GiB",
                )
                self.assertTrue(index.is_file())
                self.assertEqual(source.read_bytes(), original_bam)
                metrics = peak_dir / "peak_qc" / f"{assay}.peak_qc_metrics.tsv"
                self.assertIn("A.MACS3.optimized", metrics.read_text())

    @unittest.skipUnless(all(shutil.which(tool) for tool in ("fastp", "fastqc", "hisat2-build")),
                         "Requires FASTQ preprocessing and alignment tools")
    def test_monitor_uses_merged_rna_samples_and_reports_reused_jobs(self):
        import gzip

        genome = self.assembly / "test"
        reference = "".join(random.Random(42).choices("ACGT", k=1000))
        fasta = genome / "fasta/genome.fa"
        fasta.write_text(f">chr1\n{reference}\n")
        index = genome / "hisat2"
        index.mkdir()
        subprocess.run(["hisat2-build", str(fasta), str(index / "test")],
                       check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

        meta = ["filename\tlibrary\tcondition\ttechnical_replicate"]
        for library in ("A", "B"):
            for unit in ("T01", "T02"):
                source, = self.fastq(f"{library}_{unit}")
                with gzip.open(source, "wt") as handle:
                    handle.write(f"@read\n{reference[100:180]}\n+\n{'I' * 80}\n")
                meta.append(f"{source.name}\t{library}\tcontrol\t{unit}")
        metadata = self.project / "metadata.tsv"
        metadata.write_text("\n".join(meta) + "\n")
        flags = ("-m", str(metadata), "--sample-name", "library", "--sample-type", "condition",
                 "--trim-tool", "fastp")
        self.invoke_assay("rna", "1-6", *flags)
        log = cli.find_latest_run_log(self.project)
        _, rows = cli.monitor.load_progress(log)
        self.assertEqual([(row["step_num"], row["total"], row["completed"], row["pending"])
                          for row in rows], [(1, 4, 4, 0), (2, 4, 4, 0), (3, 4, 4, 0), (4, 2, 2, 0), (5, 2, 2, 0), (6, 2, 2, 0)])
        for step in range(1, 7):
            lines = [line for line in log.read_text().splitlines() if f"[STEP {step}]" in line]
            self.assertIn("first sample entered", lines[0])
            self.assertEqual(sum("first sample entered" in line for line in lines), 1)
        self.assertIn("Nothing to be done", self.invoke_assay("rna", "6", *flags))
        _, rows = cli.monitor.load_progress(cli.find_latest_run_log(self.project))
        self.assertEqual([(row["step_num"], row["state"], row["completed"])
                          for row in rows], [(6, "DONE", 2)])

    def test_rna_dry_run_groups_illumina_mates_by_sample_and_lane(self):
        for sample in ("HBR", "UHR"):
            for mate in (1, 2):
                self.fastq(f"{sample}_L001_R{mate}_001")
        output = self.invoke_assay("rna", "1-7", "--trim-tool", "fastp", "--dry-run")
        self.assertRegex(output, r"(?m)^run_fastp\s+2\s*$")
        self.assertRegex(output, r"(?m)^run_hisat2\s+2\s*$")
        self.assertIn("sample3=HBR_L001", output)
        self.assertIn("sample3=UHR_L001", output)

    def test_over_budget_planning_preserves_previous_step_state_and_bam(self):
        source = self.bam("a.bam", paired=True)
        before = source.read_bytes()
        tracking = self.project / "run_logs/steps/.step05.state"
        tracking.mkdir(parents=True)
        marker = tracking / "finished.marker"
        marker.touch()
        output = self.invoke_assay("rna", "5", "--rerun-selected-steps", memory="2GiB", expected_status=1)
        self.assertIn("Local rule touchup_bam", output)
        self.assertIn("4096 MiB", output)
        self.assertTrue(marker.exists())
        self.assertEqual(source.read_bytes(), before)
        self.assertFalse((self.project / "filtered_BAM").exists())

    @unittest.skipUnless(shutil.which("Rscript"), "Requires R")
    def test_rna_de_from_counts_with_fewer_than_1000_genes(self):
        packages = 'c("DESeq2", "ggplot2", "pheatmap", "matrixStats", "RColorBrewer")'
        check = subprocess.run(
            ["Rscript", "--vanilla", "-e", f"stopifnot(all(vapply({packages}, requireNamespace, TRUE, quietly=TRUE)))"],
            capture_output=True, timeout=60,
        )
        if check.returncode:
            self.skipTest("Requires the RNA DE R packages")

        samples = [f"{group}{rep}" for group in ("A", "B") for rep in range(1, 4)]
        metadata = self.project / "metadata.tsv"
        metadata.write_text("filename\tlibrary\tcondition\n" + "".join(
            f"{sample}\t{sample}\t{sample[0]}\n" for sample in samples
        ))
        de_dir = self.project / "DE_calling"
        de_dir.mkdir()
        counts = de_dir / f"{self.project.name}.raw_read_quant.table.txt"
        rng = random.Random(550936)
        with counts.open("w") as handle:
            handle.write("\t".join(["Geneid", *samples]) + "\n")
            for gene in range(180):
                mean = rng.uniform(30, 500)
                values = [str(int(rng.gammavariate(5, mean * (3 if gene < 60 and sample[0] == "B" else 1) / 5)))
                          for sample in samples]
                handle.write("\t".join([f"Gene{gene}", *values]) + "\n")
        original_counts = counts.read_bytes()
        de_config = self.project / "de.yaml"
        de_config.write_text("version: 1\nenrichment:\n  enabled: false\n")

        result = self.invoke_assay(
            "rna", "12", "-m", str(metadata), "--sample-name", "library", "--sample-type", "condition",
            "--de-columns", "condition", "--de-config", str(de_config), memory="12GiB",
        )
        self.assertIn("Using varianceStabilizingTransformation for QC", result)
        self.assertTrue((de_dir / "qc/vst_matrix.tsv").is_file())
        self.assertTrue((de_dir / "results/contrast_summary.tsv").is_file())
        self.assertTrue((de_dir / f"{self.project.name}.results.zip").is_file())
        self.assertEqual(counts.read_bytes(), original_counts)

    def test_chip_import_and_index_use_local_resources(self):
        source = self.bam("facility.filtered.bam", folder="filtered_BAM")
        metadata = self.project / "metadata.tsv"
        metadata.write_text("filename\tlibrary\tcell\trole\nfacility.filtered.bam\ta\tA\tchip\n")
        result = self.invoke_assay("chip", "6", "-m", str(metadata), "--sample-name", "library", "--sample-type", "cell",
                                   limits="auto")
        self.assertIn("rule import_filtered_bam:", result)
        self.assertIn("local_jobs=1", result)
        self.assertTrue((self.project / "filtered_BAM/a.filtered.bam.bai").is_file())
        self.assertTrue(source.is_file())

    @unittest.skipUnless(os.environ.get("OMNOMNOMICS_TEST_STRICT") == "1", "Requires a Linux systemd user manager")
    def test_strict_scope_runs_real_pipeline_jobs(self):
        self.assertEqual((local.platform.system(), local.platform.machine()), ("Linux", "x86_64"))
        source = self.bam("test.sorted.dups_marked.filtered.bam", folder="filtered_BAM")
        result = self.invoke_assay("rna", "6", limits="strict")
        self.assertIn("Local budget (strict)", result)
        self.assertIn("2 logical CPUs (affinity:", result)
        self.assertIn("hard cgroup memory limit", result)
        self.assertTrue(Path(f"{source}.bai").is_file())
