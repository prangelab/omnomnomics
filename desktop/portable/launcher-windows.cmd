@echo off
setlocal DisableDelayedExpansion
set "EXPLORER_ROOT=%~dp0"
set "PATH=%EXPLORER_ROOT%runtime\Library\bin;%EXPLORER_ROOT%runtime;%PATH%"
set "TCL_LIBRARY=%EXPLORER_ROOT%runtime\Library\lib\tcl8.6"
set "TK_LIBRARY=%EXPLORER_ROOT%runtime\Library\lib\tk8.6"
start "" "%EXPLORER_ROOT%runtime\pythonw.exe" -IB "%EXPLORER_ROOT%app\launcher.py" %*
