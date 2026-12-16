@echo off
setlocal DisableDelayedExpansion
set "EXPLORER_ROOT=%~dp0"
set "PATH=%EXPLORER_ROOT%runtime\Library\bin;%EXPLORER_ROOT%runtime;%PATH%"
"%EXPLORER_ROOT%runtime\python.exe" -IB "%EXPLORER_ROOT%app\install_menu.py"
if errorlevel 1 (
    pause
    exit /b 1
)
