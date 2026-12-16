"""Exercise the relocated R process, origin access and crash cleanup."""

import http.client
import json
import os
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import tempfile
import time
from urllib.parse import urlsplit
import uuid

from run_gui import fixture, snapshot


def until(predicate, process, timeout=30):
    end = time.monotonic() + timeout
    while time.monotonic() < end:
        if predicate():
            return
        if process and process.poll() is not None:
            raise RuntimeError(f"Backend exited with {process.returncode}")
        time.sleep(0.1)
    raise RuntimeError("Backend check timed out")


def content(endpoint, cookie=None):
    connection = http.client.HTTPConnection(endpoint.hostname, endpoint.port, timeout=3)
    try:
        connection.request("GET", "/", headers={"Cookie": cookie} if cookie else {})
        response = connection.getresponse()
        assert response.status == 200
        return response.read().decode()
    finally:
        connection.close()


def main():
    source = Path(sys.argv[1]).resolve(strict=True)
    blocked = [Path(p).resolve() for p in sys.argv[2:]]
    with tempfile.TemporaryDirectory(prefix="omnomnomics-isolated-") as temp:
        work = Path(temp)
        app = work / "Relocated app" / source.name
        shutil.copytree(source, app, symlinks=True)
        project = fixture(work, "ATAC", "peaks")
        root = project / "DE_calling"
        original = snapshot(root)
        # Some projects point DE_calling at a separately archived result tree.
        actual = work / "Archived results"
        root.rename(actual)
        root.symlink_to(actual, target_is_directory=True)
        resources = app / "Contents/Resources"
        session = work / "backend"
        session.mkdir()
        parent = subprocess.Popen(["/bin/sleep", "60"])
        cookie = uuid.uuid4().hex
        env = {
            "PATH": "/usr/bin:/bin", "HOME": str(session), "R_HOME": str(resources / "R"),
            "TMPDIR": str(session), "R_LIBS_USER": str(session / "no-user-library"),
            "OMNOMNOMICS_SESSION": cookie, "OMNOMNOMICS_DE_APP_PROJECT": str(root),
            "LANG": "en_US.UTF-8",
        }
        command = [
            app / "Contents/MacOS/ExplorerR", "--vanilla", "--slave",
            f"--file={resources / 'launch.R'}", "--args", resources / "shiny_app", str(parent.pid)
        ]
        if blocked:
            rules = " ".join("(deny file-read* (subpath " + json.dumps(str(path)) + "))" for path in blocked)
            command = ["/usr/bin/sandbox-exec", "-p", "(version 1) (allow default) " + rules, *command]
        log_path = work / "backend.log"
        with log_path.open("w") as log:
            backend = subprocess.Popen(command, env=env, cwd=session, stdout=log, stderr=log)
            try:
                until((session / "ready").exists, backend)
                endpoint = urlsplit((session / "ready").read_text().strip())
                assert endpoint.hostname == "127.0.0.1"
                assert "Open this project in the desktop app." in content(endpoint)
                assert "Open this project in the desktop app." in content(endpoint, "omnom_session=incorrect")
                assert "Differential Explorer" in content(endpoint, f"omnom_session={cookie}")
                parent.send_signal(signal.SIGKILL)
                parent.wait(timeout=5)
                assert backend.wait(timeout=10) == 0
                assert not session.exists()
                assert snapshot(root) == original
            except Exception:
                print(log_path.read_text(), file=sys.stderr)
                raise
            finally:
                for process in (backend, parent):
                    if process.poll() is None:
                        process.terminate()
                        process.wait(timeout=5)
    print("PASS relocated runtime, symlinked results, loopback authentication, forced parent exit and session cleanup")
    if blocked:
        print("PASS R worked with these development trees denied:", ", ".join(str(p) for p in blocked))


if __name__ == "__main__":
    main()
