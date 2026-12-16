# Omnomnomics DE Explorer

Extract the entire archive and keep its folders together. Open
**Omnomnomics DE Explorer** on Linux or **Omnomnomics DE Explorer.cmd** on
Windows. The launcher opens the Explorer in the default browser. In Project,
enter the path to a directory containing `DE_calling` or to `DE_calling`
itself, then select **Load project**. Browser downloads contain the requested
PDF or TSV. Select **Stop Explorer** when finished. Closing the last connected
tab also stops the backend after a brief grace period.

On Windows, the startup window shows the current phase and elapsed time.
It closes once the browser connects. Select **Cancel** to stop startup.
The launcher allows up to four minutes to start the backend and up to
four more minutes for the browser to connect.

Runtime diagnostics are written under `omnomnomics-explorer` in the user's
state directory on Linux or Local AppData on Windows.
