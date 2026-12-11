"""Memory monitoring for a local workflow without a memory cgroup."""

import os
import signal
import time
from collections import defaultdict
from contextlib import contextmanager, suppress
from dataclasses import dataclass
from pathlib import Path
from threading import Event, Thread


PROC_ROOT = Path("/proc")
MIB = 1024 ** 2
PAGE_BYTES = os.sysconf("SC_PAGE_SIZE")


@dataclass(frozen=True)
class ProcessMemory:
    pid: int
    parent: int
    group: int
    session: int
    started: int
    rss: int

    @property
    def identity(self):
        return self.pid, self.started


def read_process(pid):
    try:
        # The command name in parentheses can contain spaces and closing parentheses.
        fields = (PROC_ROOT / str(pid) / "stat").read_text(errors="replace").rpartition(")")[2].split()
        if len(fields) >= 22 and fields[0] not in ("Z", "X"):
            return ProcessMemory(pid, int(fields[1]), int(fields[2]), int(fields[3]), int(fields[19]),
                                 max(0, int(fields[21])) * PAGE_BYTES)
    except (FileNotFoundError, ProcessLookupError, PermissionError, ValueError):
        pass
    return None


def proportional_memory(process):
    try:
        with (PROC_ROOT / str(process.pid) / "smaps_rollup").open() as rollup:
            for line in rollup:
                if line.startswith("Pss:"):
                    return int(line.split()[1]) * 1024, False
    except (OSError, ValueError, IndexError):
        pass
    return process.rss, True


class WorkflowProcesses:
    """Track a private session and any descendants seen moving out of it."""

    def __init__(self, leader):
        self.leader = leader
        root = read_process(leader)
        self.leader_identity = root.identity if root and root.session == leader else None
        self.known = set()

    def members(self):
        processes = {}
        children = defaultdict(list)
        for path in PROC_ROOT.iterdir():
            if path.name.isascii() and path.name.isdecimal():
                process = read_process(int(path.name))
                if process:
                    processes[process.pid] = process
                    children[process.parent].append(process)
        leader = processes.get(self.leader)
        if self.leader_identity is None and leader and leader.session == self.leader:
            self.leader_identity = leader.identity
        own_session = self.leader_identity is not None and (not leader or leader.identity == self.leader_identity)
        members = {process.pid: process for process in processes.values()
                   if (own_session and process.session == self.leader) or process.identity in self.known}
        pending = list(members)
        while pending:
            for child in children[pending.pop()]:
                if child.pid not in members:
                    members[child.pid] = child
                    pending.append(child.pid)
        self.known = {process.identity for process in members.values()}
        return list(members.values())


def signal_member(process, signum):
    # A pidfd also protects against PID reuse after the identity check.
    fd = None
    if hasattr(os, "pidfd_open") and hasattr(signal, "pidfd_send_signal"):
        with suppress(OSError):
            fd = os.pidfd_open(process.pid)
    try:
        current = read_process(process.pid)
        if current and current.identity == process.identity:
            if fd is None:
                os.kill(process.pid, signum)
            else:
                signal.pidfd_send_signal(fd, signum)
    except ProcessLookupError:
        pass
    finally:
        if fd is not None:
            os.close(fd)


class MemoryWatch:
    def __init__(self, limit_mib):
        self.limit_bytes = limit_mib * MIB
        self.peak_rss = 0
        self.samples = 0
        self.failure = None

    @contextmanager
    def monitor(self, process):
        done = Event()
        worker = Thread(target=self.watch, args=(process.pid, done), name="local-memory-watch")
        worker.start()
        try:
            yield
        finally:
            done.set()
            worker.join()

    def watch(self, leader, done):
        tree = WorkflowProcesses(leader)
        members = []
        try:
            while not done.is_set():
                members = tree.members()
                if members:
                    controller = read_process(os.getpid())
                    processes = [*members, controller] if controller else members
                    rss = sum(process.rss for process in processes)
                    self.samples += 1
                    self.peak_rss = max(self.peak_rss, rss)
                    if rss >= self.limit_bytes:
                        detailed = [proportional_memory(process) for process in processes]
                        measured = sum(memory for memory, _ in detailed)
                        if measured >= self.limit_bytes and not done.is_set():
                            metric = "PSS with RSS fallback" if any(fallback for _, fallback in detailed) else "PSS"
                            self.failure = (f"Local memory watchdog stopped the run at "
                                            f"{measured / MIB:.1f} MiB ({metric}). "
                                            f"Budget: {self.limit_bytes // MIB} MiB.")
                            break
                done.wait(0.5)
        except OSError as exc:
            self.failure = f"Local memory watchdog could not read process memory: {exc}"
        if self.failure:
            self.stop_workflow(tree, members, leader)

    def stop_workflow(self, tree, members, leader):
        # Snakemake catches SIGINT and can mark the interrupted jobs and release its locks.
        with suppress(ProcessLookupError):
            os.killpg(leader, signal.SIGINT)
        try:
            for process in members:
                if process.group != leader:
                    signal_member(process, signal.SIGINT)
            deadline = time.monotonic() + 3
            while time.monotonic() < deadline:
                members = tree.members()
                if not members:
                    return
                time.sleep(0.1)
            for process in members:
                if process.group != leader:
                    signal_member(process, signal.SIGKILL)
            if any(process.group == leader for process in members):
                with suppress(ProcessLookupError):
                    os.killpg(leader, signal.SIGKILL)
        except OSError:
            # The original process group is also available if /proc became unreadable.
            with suppress(ProcessLookupError):
                os.killpg(leader, signal.SIGKILL)
