"""Execution selection and resource controls for single-host pipeline runs."""

import errno
import fcntl
import inspect
import os
import platform
import re
import shutil
import signal
import subprocess
import sys
import tempfile
import uuid
from contextlib import contextmanager, nullcontext
from dataclasses import dataclass
from pathlib import Path

from omnomnomics.local_memory import MIB


LOCAL_FLAGS = {
    "local_cores": "cores",
    "local_memory": "memory",
    "local_max_parallel_jobs": "max_parallel_jobs",
    "local_limits": "limits",
}
SCOPE_ENV = "OMNOMNOMICS_LOCAL_SCOPE"
SCOPE_STATE_ENV = "OMNOMNOMICS_LOCAL_SCOPE_STATE"
CGROUP_ROOT = Path("/sys/fs/cgroup")


class ExecutionError(ValueError):
    pass


class MemoryScopeUnavailable(ExecutionError):
    pass


def select_execution(args, config):
    requested = args.execution or config.get("execution", "auto")
    if requested not in ("auto", "local", "slurm"):
        raise ExecutionError("Execution must be auto, local, or slurm.")
    sbatch = shutil.which("sbatch")
    execution = ("slurm" if sbatch else "local") if requested == "auto" else requested
    if execution == "slurm":
        supplied = ["--" + flag.replace("_", "-") for flag in LOCAL_FLAGS if getattr(args, flag) is not None]
        if supplied:
            raise ExecutionError(f"{', '.join(supplied)} require local execution. Effective execution is Slurm. "
                                 "Use --execution local to run on this host.")
        if not sbatch:
            raise ExecutionError("Slurm execution requires sbatch on PATH.")
        return requested, execution, None
    if (platform.system(), platform.machine().lower()) != ("Linux", "x86_64"):
        raise ExecutionError("Local pipeline execution supports Linux x86-64. "
                             f"Requested execution: {requested}. Effective execution: local.")
    return requested, execution, LocalBudget.resolve(args, config.get("local", {}))


def positive_integer(value, label):
    if isinstance(value, bool) or not re.fullmatch(r"[1-9][0-9]*", str(value)):
        raise ExecutionError(f"{label} must be a positive integer.")
    return int(value)


@dataclass(frozen=True)
class LocalBudget:
    cores: int
    memory_mib: int
    jobs: int
    limits: str
    step_memory_mib: dict

    @property
    def job_memory_mib(self):
        return self.memory_mib - max(512, self.memory_mib // 8)

    @classmethod
    def resolve(cls, args, defaults):
        if not isinstance(defaults, dict):
            raise ExecutionError("The local site configuration must be a mapping.")
        values = dict(defaults)
        values.update({key: getattr(args, flag) for flag, key in LOCAL_FLAGS.items()
                       if getattr(args, flag) is not None})
        if "cores" not in values or "memory" not in values:
            available = len(os.sched_getaffinity(0))
            raise ExecutionError(f"Local execution requires --local-cores and --local-memory or site defaults. "
                                 f"CPU affinity allows {available} threads. Example: "
                                 f"--local-cores {min(4, available)} --local-memory 8GiB")
        cores = positive_integer(values["cores"], "Local cores")
        affinity = len(os.sched_getaffinity(0))
        if cores > affinity:
            raise ExecutionError(f"Local cores ({cores}) exceed this process's CPU affinity ({affinity}).")
        memory = re.fullmatch(r"([1-9][0-9]*)\s*(MiB|GiB)", str(values["memory"]), re.IGNORECASE)
        if not memory:
            raise ExecutionError("Local memory must use MiB or GiB, for example 8192MiB or 8GiB.")
        memory_mib = int(memory[1]) * (1024 if memory[2].lower() == "gib" else 1)
        if memory_mib < 1024:
            raise ExecutionError("Local memory must be at least 1GiB, including controller overhead.")
        limits = values.get("limits", "auto")
        if limits not in ("auto", "strict", "planned"):
            raise ExecutionError("Local limits must be auto, strict, or planned.")
        overrides = values.get("step_memory_mib", {})
        if not isinstance(overrides, dict):
            raise ExecutionError("local.step_memory_mib must map internal step numbers to MiB.")
        overrides = {str(positive_integer(step, "Internal step")): positive_integer(mem, f"Step {step} memory")
                     for step, mem in overrides.items()}
        if set(overrides) - {str(step) for step in range(1, 18)}:
            raise ExecutionError("local.step_memory_mib accepts internal steps 1 through 17.")
        return cls(cores, memory_mib, positive_integer(values.get("max_parallel_jobs", 1), "Local jobs"),
                   limits, overrides)

    def snakemake_args(self):
        return [
            "--profile", "none", "--scheduler", "greedy",
            "--cores", str(self.cores),
            "--resources", f"mem_mb={self.job_memory_mib}", f"local_jobs={self.jobs}",
            "--default-resources", "mem_mb=1024", "local_jobs=1",
        ]


# Thread targets and initial memory estimates for internal workflow steps.
STEP_RESOURCES = (
    (4, 2048), (2, 1024), (8, 4096), (4, 2048), (8, 4096), (2, 1024),
    (4, 4096), (4, 4096), (1, 2048), (1, 8192), (4, 8192), (1, 8192),
    (2, 8192), (2, 8192), (1, 16384), (4, 8192), (2, 4096),
)


def local_rule_resources(config):
    budget = config["LOCAL_BUDGET"]
    threads = {str(step): min(cores, budget["cores"]) for step, (cores, _) in enumerate(STEP_RESOURCES, 1)}
    memory = {str(step): mem for step, (_, mem) in enumerate(STEP_RESOURCES, 1)}
    memory.update(budget["step_memory_mib"])
    if config["THEMAPTOOL"] in ("star", "star_te"):
        # STAR's two-pass mode needs room beyond the in-memory genome index.
        index_dir = Path(config["STAR_GENOME_DIR"])
        index_bytes = sum((index_dir / name).stat().st_size for name in ("Genome", "SA", "SAindex")
                          if (index_dir / name).is_file())
        memory["3"] = max(memory["3"], 2048 + (2 * index_bytes + MIB - 1) // MIB)
    return threads, memory


REQUIRED_EXECUTABLES = {
    "run_fastp": ("fastp",),
    "run_fastp_se": ("fastp",),
    "run_skewer": ("skewer",),
    "run_skewer_se": ("skewer",),
    "run_fastqc": ("fastqc",),
    "run_fastqc_se": ("fastqc",),
    "run_hisat2": ("hisat2", "samtools"),
    "run_star": ("STAR",),
    "run_star_te": ("STAR",),
    "merge_bam": ("samtools",),
    "touchup_bam": ("samtools",),
    "index_bam": ("samtools",),
    "bam_stats": ("samtools",),
    "call_DE": ("Rscript",),
    "call_DE_chrom": ("Rscript",),
}


def checked_memory_request(requested, budget_mib):
    # Snakemake 7 caps the returned value at the global limit after evaluating it.
    uses_input = callable(requested) and "input" in inspect.signature(requested).parameters

    def memory(wildcards, input, rulename):
        if callable(requested):
            needed = requested(wildcards, input=input) if uses_input else requested(wildcards)
        else:
            needed = requested
        if needed > budget_mib:
            raise ExecutionError(f"Local rule {rulename} ({wildcards}) needs {needed} MiB. "
                                 f"Only {budget_mib} MiB is available to jobs after controller overhead.")
        missing = [exe for exe in REQUIRED_EXECUTABLES.get(rulename, ()) if shutil.which(exe) is None]
        if missing:
            raise ExecutionError(f"Local rule {rulename} requires {', '.join(missing)} on PATH. "
                                 "Activate the pipeline environment.")
        return needed
    return memory


@contextmanager
def project_lock(project):
    path = Path(project) / ".omnomnomics-execution.lock"
    with path.open("a") as handle:
        try:
            fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise ExecutionError(f"An Omnomnomics run is already preparing or running in {project}.") from exc
        yield


def project_locked(project):
    try:
        with (Path(project) / ".omnomnomics-execution.lock").open() as handle:
            fcntl.flock(handle, fcntl.LOCK_SH | fcntl.LOCK_NB)
    except FileNotFoundError:
        return False
    except BlockingIOError:
        return True
    return False


def limit_cpu_affinity(cores):
    available = os.sched_getaffinity(0)
    if len(available) < cores:
        raise ExecutionError(f"Local cores ({cores}) exceed this process's CPU affinity ({len(available)}).")
    selected = set(sorted(available)[:cores])
    if selected != available:
        os.sched_setaffinity(0, selected)
    if os.sched_getaffinity(0) != selected:
        raise ExecutionError("Could not verify the requested local CPU affinity.")


def scope_cgroup():
    for line in Path("/proc/self/cgroup").read_text().splitlines():
        if line.startswith("0::/"):
            return CGROUP_ROOT / line.removeprefix("0::/").lstrip("/")
    raise MemoryScopeUnavailable("A hard local memory limit requires cgroup v2.")


def verify_scope(unit, budget):
    group = scope_cgroup()
    if group.name != unit:
        raise ExecutionError(f"Expected local memory scope {unit}; found {group}.")
    try:
        memory = (group / "memory.max").read_text().strip()
        if memory == "max":
            raise MemoryScopeUnavailable(f"The local RAM limit is missing in {group}.")
        if int(memory) != budget.memory_mib * MIB:
            raise ExecutionError(f"The RAM limit in {group} differs from the requested local budget.")
        for parent in group.parents:
            if parent == CGROUP_ROOT or CGROUP_ROOT not in parent.parents:
                break
            memory_file = parent / "memory.max"
            if memory_file.exists():
                memory = memory_file.read_text().strip()
                if memory != "max" and int(memory) < budget.memory_mib * MIB:
                    raise ExecutionError(f"Local memory budget exceeds the memory limit of {parent}.")
    except ExecutionError:
        raise
    except FileNotFoundError as exc:
        attribute = Path(exc.filename).name
        raise MemoryScopeUnavailable(
            f"A hard local memory limit is unavailable: {attribute} is missing in {group}."
        ) from exc
    except (OSError, ValueError) as exc:
        raise ExecutionError(f"Cannot verify local cgroup limits in {group}: {exc}") from exc
    return group


def scope_swap_policy():
    try:
        mib = int((scope_cgroup() / "memory.swap.max").read_text().strip()) / MIB
        return f"scope swap limit: {mib:g} MiB"
    except (OSError, ValueError):
        return "swap managed by the host"


def enter_scope(budget, argv):
    unit = os.environ.get(SCOPE_ENV)
    if unit:
        state_path = os.environ.get(SCOPE_STATE_ENV)
        if not state_path:
            raise ExecutionError("The local memory scope is missing its startup state.")
        state = Path(state_path)
        with state.open("x") as handle:
            handle.write("starting")
        try:
            verify_scope(unit, budget)
        except MemoryScopeUnavailable:
            state.write_text("unavailable")
            raise
        # A failed workflow must never be attempted again without its memory limit.
        state.write_text("verified")
        return None
    runner, controller = shutil.which("systemd-run"), shutil.which("systemctl")
    if not runner or not controller:
        message = "A hard local memory limit requires systemd-run and systemctl with a user manager."
        if budget.limits == "strict":
            raise ExecutionError(message)
        print(f"{message} Using Snakemake reservations and a memory watchdog.", file=sys.stderr, flush=True)
        return None
    code, status = launch_scope(runner, controller, budget, argv, swap_options=["--property=MemorySwapMax=0"])
    if code == 1 and not status:
        # Older hosts can reject the optional swap property before launching the CLI.
        code, status = launch_scope(runner, controller, budget, argv, swap_options=[])
    if budget.limits == "auto" and code == 1 and status in ("", "unavailable"):
        print("The host did not start a scope with a hard memory limit. "
              "Using Snakemake reservations and a memory watchdog.", file=sys.stderr, flush=True)
        return None
    return code


def launch_scope(runner, controller, budget, argv, swap_options):
    unit = f"omnomnomics-{uuid.uuid4().hex}.scope"
    command = [
        runner, "--user", "--scope", "--quiet", f"--unit={unit}",
        f"--property=MemoryMax={budget.memory_mib * MIB}", *swap_options,
        "--", sys.executable, "-m", "omnomnomics.cli", *argv,
    ]
    with tempfile.TemporaryDirectory(prefix="omnomnomics-memory-") as directory:
        state = Path(directory) / "scope-state"
        env = dict(os.environ, **{SCOPE_ENV: unit, SCOPE_STATE_ENV: str(state)})
        try:
            code = run_process(command, env=env)
            status = state.read_text() if state.exists() else ""
            if status == "verified":
                code = report_unfinished_scope(controller, unit, state.with_name("run-log"), code)
        finally:
            # Stop any descendants remaining in the scope after the controller exits.
            try:
                subprocess.run([controller, "--user", "stop", unit], capture_output=True, timeout=15, check=False)
            except subprocess.TimeoutExpired as exc:
                raise ExecutionError(f"Timed out while stopping the local scope {unit}.") from exc
    return code, status


def report_unfinished_scope(controller, unit, run_log_pointer, code):
    has_run_log = run_log_pointer.is_file()
    if not has_run_log and code < 128:
        return code

    message = f"Local memory scope {unit} exited with code {code} before the workflow recorded its end status."
    try:
        result = subprocess.run([controller, "--user", "show", "--property=Result", "--value", unit],
                                capture_output=True, text=True, timeout=3, check=False)
        if result.returncode == 0 and result.stdout.strip() not in ("", "success"):
            message += f" systemd scope result: {result.stdout.strip()}."
    except (OSError, subprocess.TimeoutExpired):
        pass
    print(message, file=sys.stderr, flush=True)
    if has_run_log:
        try:
            with Path(run_log_pointer.read_text()).open("a") as log:
                log.write(f"{message}\n")
        except OSError as exc:
            print(f"Cannot append the scope exit status to the run log: {exc}", file=sys.stderr, flush=True)
    return code or 1


def oom_kills():
    if not os.environ.get(SCOPE_ENV):
        return 0
    events = (scope_cgroup() / "memory.events").read_text().splitlines()
    return int(dict(line.split() for line in events).get("oom_kill", 0))


def run_process(command, *, cwd=None, env=None, log=None, memory_watch=None):
    """Run on the foreground CLI and forward termination to the child process group."""
    caught_signal = None

    def handle_signal(signum, _frame):
        nonlocal caught_signal
        caught_signal = signum
        raise InterruptedError(errno.EINTR, signal.Signals(signum).name)

    previous = {sig: signal.signal(sig, handle_signal) for sig in (signal.SIGINT, signal.SIGTERM, signal.SIGHUP)}
    try:
        with subprocess.Popen(command, cwd=cwd, env=env, start_new_session=True,
                              stdin=subprocess.DEVNULL,
                              stdout=subprocess.PIPE if log else None,
                              stderr=subprocess.STDOUT if log else None,
                              text=True, errors="replace", bufsize=1) as process:
            try:
                with memory_watch.monitor(process) if memory_watch else nullcontext():
                    if log:
                        for line in process.stdout:
                            log.write(line)
                            log.flush()
                            print(line, end="", flush=True)
                    code = process.wait()
                if memory_watch and memory_watch.failure:
                    return 1
                return code if code >= 0 else 128 - code
            finally:
                if caught_signal is not None:
                    for sig in previous:
                        signal.signal(sig, signal.SIG_IGN)
                    terminate_process_group(process, caught_signal)
    except InterruptedError:
        if caught_signal is None:
            raise
        return 128 + caught_signal
    finally:
        for sig, handler in previous.items():
            signal.signal(sig, handler)


def terminate_process_group(process, signum):
    try:
        os.killpg(process.pid, signum)
        process.wait(timeout=5)
        # A shell can exit before its pipeline processes do.
        os.killpg(process.pid, signal.SIGKILL)
    except subprocess.TimeoutExpired:
        try:
            os.killpg(process.pid, signal.SIGKILL)
        except ProcessLookupError:
            pass
        process.wait()
    except ProcessLookupError:
        pass
