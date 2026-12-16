"""Supervise the Explorer's bundled local Shiny backend."""

import argparse
import os
from pathlib import Path
import re
import secrets
import signal
import subprocess
import sys
import tempfile
import time
import webbrowser


ASSETS = Path(__file__).resolve().parent
RUNTIME = ASSETS.parent / "runtime"
STARTUP_TIMEOUT = 90
BROWSER_TIMEOUT = 120
WINDOWS_WAIT_TIMEOUT = 240
READY_URL = re.compile(r"http://127[.]0[.]0[.]1:([1-9][0-9]{0,4})/?")


def backend_command(runtime, assets, windows):
    script = assets / "browser.R"
    if windows:
        for directory in (runtime / "Library/lib/R", runtime / "Lib/R", runtime / "R"):
            for binary in (directory / "bin/x64/Rscript.exe", directory / "bin/Rscript.exe"):
                if binary.is_file():
                    return [str(binary), "--vanilla", str(script), str(assets)], directory
    else:
        directory = runtime / "lib/R"
        binary = directory / "bin/exec/R"
        if binary.is_file():
            return [str(binary), "--vanilla", "--slave", f"--file={script}", "--args", str(assets)], directory
    raise FileNotFoundError("The bundled R runtime is missing. Extract the entire Explorer archive.")


def backend_environment(runtime, r_home, scratch, token, project, windows):
    env = {key: value for key, value in os.environ.items()
           if not key.startswith(("R_LIBS", "R_ENVIRON", "R_PROFILE"))}
    env.update(R_HOME=str(r_home), R_LIBS_USER=str(scratch / "empty-r-library"),
               R_LIBS_SITE=str(scratch / "empty-r-library"),
               OMNOMNOMICS_BROWSER_TOKEN=token, OMNOMNOMICS_BROWSER_PROJECT=project,
               TMP=str(scratch), TEMP=str(scratch), TMPDIR=str(scratch),
               OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    if windows:
        search = (r_home / "bin/x64", r_home / "bin", runtime / "Library/bin", runtime)
        env["PATH"] = os.pathsep.join([*map(str, search), env.get("PATH", "")])
    else:
        env["LD_LIBRARY_PATH"] = os.pathsep.join(map(str, (r_home / "lib", runtime / "lib")))
        fonts = runtime / "etc/fonts"
        if fonts.is_dir():
            env["FONTCONFIG_PATH"] = str(fonts)
    return env


def wait_for_marker(process, marker, timeout, phase, progress=None):
    deadline = time.monotonic() + timeout
    while time.monotonic() < deadline:
        if marker.is_file():
            return
        status = process.poll()
        if status is not None:
            raise RuntimeError(f"The Explorer backend exited before {phase} (status {status}).")
        if progress is not None:
            progress()
        time.sleep(0.1)
    raise RuntimeError(f"The Explorer timed out waiting for {phase} after {timeout} seconds.")


def wait_ready(process, ready, timeout=STARTUP_TIMEOUT, progress=None):
    wait_for_marker(process, ready, timeout, "backend startup", progress)
    url = ready.read_text(encoding="utf-8").strip()
    match = READY_URL.fullmatch(url)
    if match is None or int(match[1]) > 65535:
        raise RuntimeError("The Explorer backend returned an invalid loopback address.")
    return url.rstrip("/") + "/"


def stop_backend(process):
    if process.poll() is not None:
        return
    process.terminate()
    try:
        process.wait(timeout=5)
    except subprocess.TimeoutExpired:
        process.kill()
        process.wait()


def interrupted(_signum, _frame):
    raise KeyboardInterrupt


def state_directory(windows):
    if windows:
        base = Path(os.environ.get("LOCALAPPDATA", Path.home() / "AppData/Local"))
    else:
        base = Path(os.environ.get("XDG_STATE_HOME") or Path.home() / ".local/state")
    directory = base / "omnomnomics-explorer"
    directory.mkdir(mode=0o700, parents=True, exist_ok=True)
    return directory


def show_failure(message, windows):
    if sys.stderr is not None:
        print(message, file=sys.stderr)
    if windows:
        from ctypes import windll
        windll.user32.MessageBoxW(None, message, "Omnomnomics DE Explorer", 0x10)


class StartupWindow:
    def __init__(self, root):
        from tkinter import ttk

        self.root = root
        self.started = time.monotonic()
        self.cancelled = False
        root.title("Omnomnomics DE Explorer")
        root.resizable(False, False)
        root.protocol("WM_DELETE_WINDOW", self.cancel)
        panel = ttk.Frame(root, padding=18)
        panel.grid()
        self.status = ttk.Label(panel, width=48)
        self.status.grid(sticky="w")
        bar = ttk.Progressbar(panel, mode="indeterminate", length=310)
        bar.grid(sticky="ew", pady=12)
        bar.start(80)
        ttk.Button(panel, text="Cancel", command=self.cancel).grid(sticky="e")

    def cancel(self):
        self.cancelled = True

    def show(self, message):
        elapsed = int(time.monotonic() - self.started)
        self.status.configure(text=f"{message} ({elapsed} s)")
        self.root.update()
        if self.cancelled:
            raise KeyboardInterrupt


def windows_startup_window(log):
    import tkinter

    root = None
    try:
        root = tkinter.Tk()
        return StartupWindow(root)
    except tkinter.TclError as exc:
        if root is not None:
            root.destroy()
        log.write(f"Could not display the startup window: {exc}\n".encode("utf-8"))
        log.flush()
        return None


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", nargs="?", type=Path, help="Project or DE_calling directory")
    parser.add_argument("--no-browser", action="store_true", help="Print the local session URL for testing")
    args = parser.parse_args(argv)
    project = str(args.project.expanduser().resolve()) if args.project is not None else ""
    windows = os.name == "nt"
    progress = None
    log_path = None
    try:
        command, r_home = backend_command(RUNTIME, ASSETS, windows)
        token = secrets.token_hex(32)
        state = state_directory(windows)
        with tempfile.TemporaryDirectory(prefix="omnomnomics-session-") as directory, \
                tempfile.NamedTemporaryFile(prefix="explorer-", suffix=".log", dir=state, delete=False) as log:
            log_path = Path(log.name)
            scratch = Path(directory)
            env = backend_environment(RUNTIME, r_home, scratch, token, project, windows)
            progress = windows_startup_window(log) if windows and not args.no_browser else None
            if progress is not None:
                progress.show("Starting the bundled R runtime")
            process = subprocess.Popen(command, cwd=scratch, env=env, stdin=subprocess.DEVNULL,
                                       stdout=log, stderr=subprocess.STDOUT,
                                       creationflags=subprocess.CREATE_NO_WINDOW if windows else 0)
            try:
                backend_timeout = WINDOWS_WAIT_TIMEOUT if windows else STARTUP_TIMEOUT
                browser_timeout = WINDOWS_WAIT_TIMEOUT if windows else BROWSER_TIMEOUT

                def show_backend_progress():
                    message = "Starting the bundled R runtime"
                    if (scratch / "loading-shiny").exists():
                        message = "Loading Shiny and R packages"
                    progress.show(message)

                url = wait_ready(process, scratch / "ready", backend_timeout,
                                 show_backend_progress if progress else None)
                url = f"{url}#session={token}"
                if args.no_browser:
                    print(url, flush=True)
                else:
                    if progress is not None:
                        progress.show("Opening the default browser")
                    if not webbrowser.open(url):
                        raise RuntimeError("Could not open the default browser.")
                wait_for_marker(process, scratch / "joined", browser_timeout, "the browser connection",
                                (lambda: progress.show("Connecting to the browser")) if progress else None)
                if progress is not None:
                    progress.root.destroy()
                    progress = None
                status = process.wait()
                if status:
                    raise RuntimeError(f"The Explorer backend exited with status {status}.")
            finally:
                stop_backend(process)
    except KeyboardInterrupt:
        return 130
    except (OSError, RuntimeError) as exc:
        if progress is not None:
            progress.root.destroy()
            progress = None
        message = str(exc)
        if log_path is not None:
            message += f"\nLog: {log_path}"
        show_failure(message, windows)
        return 1
    finally:
        if progress is not None:
            progress.root.destroy()
    return 0


if __name__ == "__main__":
    signal.signal(signal.SIGTERM, interrupted)
    sys.exit(main())
