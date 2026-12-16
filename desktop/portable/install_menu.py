"""Register the extracted Explorer in the current user's application menu."""

import os
from pathlib import Path
import subprocess
import tempfile


ROOT = Path(__file__).resolve().parents[1]
NAME = "Omnomnomics DE Explorer"
WEB = ROOT / "app" / "web"


def desktop_string(value):
    return value.replace("\\", "\\\\").replace("\n", "\\n").replace("\t", "\\t").replace("\r", "\\r")


def desktop_argument(value):
    value = value.replace("%", "%%")
    escaped = "".join("\\" + char if char in '\\"$`' else char for char in value)
    return '"' + escaped + '"'


def install_linux():
    launcher = (ROOT / NAME).resolve(strict=True)
    icon = (WEB / "explorer-icon.png").resolve(strict=True)
    if not os.access(launcher, os.X_OK):
        raise OSError(f"{launcher} is not executable. Extract the complete Linux archive.")
    data_home = Path(os.environ.get("XDG_DATA_HOME", ""))
    if not data_home.is_absolute():
        data_home = Path.home() / ".local" / "share"
    applications = data_home / "applications"
    applications.mkdir(parents=True, exist_ok=True)
    destination = applications / "org.prangelab.omnomnomics.de-explorer.desktop"
    command = "/bin/sh -c " + desktop_argument('exec "$1"') + " sh " + desktop_argument(str(launcher))
    entry = (
        "[Desktop Entry]\n"
        "Type=Application\n"
        f"Name={NAME}\n"
        f"Exec={desktop_string(command)}\n"
        f"TryExec={desktop_string(str(launcher))}\n"
        f"Icon={desktop_string(str(icon))}\n"
        "Terminal=false\n"
        "Categories=Science;Biology;\n"
    )
    with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", dir=applications, delete=False) as stream:
        temporary = Path(stream.name)
        try:
            stream.write(entry)
            stream.close()
            temporary.chmod(0o644)
            temporary.replace(destination)
        finally:
            temporary.unlink(missing_ok=True)
    print(f"Added {NAME} to the applications menu.")


def install_windows():
    launcher = (ROOT / f"{NAME}.cmd").resolve(strict=True)
    icon = (WEB / "explorer-icon.ico").resolve(strict=True)
    powershell = Path(os.environ["SystemRoot"]) / "System32/WindowsPowerShell/v1.0/powershell.exe"
    script = """
$ErrorActionPreference = 'Stop'
$programs = [Environment]::GetFolderPath('Programs')
if (-not $programs) { throw 'Cannot locate the current user Start menu.' }
$shell = New-Object -ComObject WScript.Shell
$link = $shell.CreateShortcut((Join-Path $programs 'Omnomnomics DE Explorer.lnk'))
$link.TargetPath = $env:OMNOMNOMICS_MENU_LAUNCHER
$link.WorkingDirectory = Split-Path -LiteralPath $link.TargetPath
$link.Description = 'Omnomnomics DE Explorer'
$link.IconLocation = $env:OMNOMNOMICS_MENU_ICON + ',0'
$link.Save()
"""
    environment = dict(os.environ, OMNOMNOMICS_MENU_LAUNCHER=str(launcher), OMNOMNOMICS_MENU_ICON=str(icon))
    subprocess.run([str(powershell), "-NoProfile", "-NonInteractive", "-Command", script],
                   env=environment, check=True)
    print(f"Added {NAME} to the Start menu.")


if __name__ == "__main__":
    if os.name == "nt":
        install_windows()
    else:
        install_linux()
