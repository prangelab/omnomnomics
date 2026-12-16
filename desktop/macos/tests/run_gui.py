"""Test the relocated arm64 app in an Aqua login session."""

import csv
import hashlib
import os
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import tempfile
import time


def fixture(work, assay, suffix, coefficient=False):
    project = work / f"{assay} Test Project"
    root = project / "DE_calling"
    label = f"{assay}_B_vs_A"
    results = root / "analysis with spaces"
    contrast = results / label
    enrichment = contrast / "clusterProfiler"
    enrichment.mkdir(parents=True)
    (root / "qc").mkdir()
    (root / "metadata_derived.tsv").write_text("sample_id\tcondition\ns1\tA\ns2\tA\ns3\tB\ns4\tB\n")
    kind = "coefficient" if coefficient else "factor"
    (results / "contrast_plan.tsv").write_text(
        "contrast_label\tcontrast_type\tfactor\tnumerator\tdenominator\tcoefficient_name\n"
        f"{label}\t{kind}\tcondition\tB\tA\tcondition_B_vs_A\n")
    (contrast / f"{label}.diff_{suffix}.DESeq2.txt").write_text(
        "gene_id\tfeature_label\tbaseMean\tlog2FoldChange\tpadj\n"
        "region01\tFeature 01\t24\t2.75\t0.002\n"
        "region02\tFeature 02\t90\t-3.5\t0.01\n"
        "region03\tFeature 03\t27\t-0.1\t0.7\n"
        "region04\tFeature 04\t33\t2.2\tNA\n")
    (root / "qc/vst_matrix.tsv").write_text(
        "gene_id\ts1\ts2\ts3\ts4\nregion01\t2\t3\t7\t9\n"
        "region02\t9\t8\t3\t1\nregion03\t5\t6\t5\t7\nregion04\t5\t8\t10\t9\n")
    (enrichment / f"{label}.Hallmark.up.ORA.tsv").write_text(
        "ID\tDescription\tp.adjust\tCount\nT1\tFirst term\t0.01\t5\nT2\tSecond term\t0.02\t3\n")
    return project


def snapshot(project):
    root = project if project.name == "DE_calling" else project / "DE_calling"
    return {path.relative_to(root): hashlib.sha256(path.read_bytes()).digest()
            for path in root.rglob("*") if path.is_file()}


def profiles(parent):
    rows = subprocess.check_output(["/bin/ps", "-axo", "pid=,ppid=,rss=,comm="], text=True)
    own_rss = 0
    backends = {}
    for row in rows.splitlines():
        pid, ppid, rss, command = row.split(None, 3)
        if int(pid) == parent:
            own_rss = int(rss)
        if int(ppid) == parent and Path(command).name in {"R", "Rscript", "ExplorerR"}:
            backends[int(pid)] = int(rss)
    return own_rss, backends


def verify(work, project, prefix):
    exported = list(work.glob(f"{prefix}*.volcano.shiny.pdf"))
    assert len(exported) == 1, (prefix, "PDF missing")
    data = exported[0].read_bytes()
    assert data.startswith(b"%PDF-") and b"%%EOF" in data[-256:]
    exported = list(work.glob(f"{prefix}*.filtered.tsv"))
    assert len(exported) == 1, (prefix, "TSV missing")
    with exported[0].open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    assert rows and all(float(row["padj"]) <= 0.05 and abs(float(row["log2FoldChange"])) >= 1 for row in rows)
    if project.parent == work or project.parent.parent == work:
        assert {r["gene_id"]: float(r["log2FoldChange"]) for r in rows} == {"region01": 2.75, "region02": -3.5}
    print(f"Verified {len(rows)} TSV rows and {len(data)} PDF bytes for {project.name}")


def main():
    source, project_arg, output = sys.argv[1:]
    work = Path(tempfile.mkdtemp(prefix="Moved Explorer ", dir=Path(output).resolve(strict=True)))
    app = work / Path(source).name
    shutil.copytree(source, app, symlinks=True)
    if project_arg == "--fixtures":
        first = fixture(work, "ATAC", "peaks")
        second = fixture(work, "ChIP", "gene_bodies", coefficient=True) / "DE_calling"
        projects = [("ATAC", first), ("ChIP", second)]
    else:
        first = Path(project_arg).resolve(strict=True)
        projects = [("", first)]
    (work / "Incomplete Project").mkdir()
    snapshots = {project: snapshot(project) for _, project in projects}
    environment = {"PATH": "/usr/bin:/bin", "HOME": os.environ["HOME"], "LANG": "en_US.UTF-8",
                   "EXPLORER_TEST_PROJECT": str(first), "EXPLORER_TEST_OUTPUT": str(work),
                   "EXPLORER_TEST_NATIVE_PANEL": os.getenv("EXPLORER_TEST_NATIVE_PANEL", "0")}
    if len(projects) > 1:
        environment["EXPLORER_TEST_SECOND_PROJECT"] = str(projects[1][1])
    app_rss = r_rss = 0
    backend_pids = set()
    started = time.monotonic()
    with (work / "app.log").open("w") as log:
        process = subprocess.Popen([app / "Contents/MacOS/Explorer"], stdout=log, stderr=log, env=environment)
        try:
            while process.poll() is None and time.monotonic() - started < 195:
                own, backend = profiles(process.pid)
                app_rss = max(app_rss, own)
                r_rss = max(r_rss, *backend.values()) if backend else r_rss
                backend_pids.update(backend)
                time.sleep(0.25)
            process.wait(timeout=2)
        finally:
            if process.poll() is None:
                process.send_signal(signal.SIGTERM)
                process.wait(timeout=5)
    log = (work / "app.log").read_text()
    print(log)
    assert process.returncode == 0 and "PASS GUI checks" in log, f"GUI test failed in {work}"
    for prefix, project in projects:
        verify(work, project, prefix)
        assert snapshot(project) == snapshots[project], f"Result tree changed: {project}"
    assert len(backend_pids) >= len(projects), "Missing owned R process"
    for pid in backend_pids:
        try:
            os.kill(pid, 0)
        except ProcessLookupError:
            continue
        raise RuntimeError(f"Backend {pid} survived application termination")
    print(f"R PIDs exited: {sorted(backend_pids)}. Elapsed {time.monotonic() - started:.2f} s.")
    print(f"Peak sampled RSS: AppKit {app_rss / 1024:.1f} MiB, R {r_rss / 1024:.1f} MiB. WebKit subprocesses excluded.")
    print(f"Artifacts: {work}")


if __name__ == "__main__":
    main()
