# Standalone browser Explorer for Linux and Windows

## Architecture

The Linux x86-64 executable and Windows x64 command launcher start the
Python interpreter in their own directory. The Python supervisor starts
the bundled R process, waits for its loopback URL and opens the default
browser. Both use the shared Shiny app and R modules under
`src/omnomnomics/workflow/R/`. Project discovery and RNA, ChIP and ATAC
result parsing use the same code as the existing Explorer.

The server binds to `127.0.0.1` on a free port. It checks the origin of
the browser connection and activates project loading only after receiving
the per-launch session token. The supervisor stops a failed or unused
backend. **Stop Explorer** exits it immediately and the last authenticated
tab closing starts a 15-second grace period. Logs and session files go
under the user's state and temporary directories. Browser downloads go
through Shiny's existing PDF and TSV handlers.

## Verified inputs

All archives come from the public Conda-forge channel at
`https://conda.anaconda.org/conda-forge/`. Both inventories contain archive
URLs, exact versions and build strings, MD5 values and SHA-256 values.
Windows metadata includes the publisher, license and UTC build timestamp.
The Conda-forge closure contains the native libraries needed by R, Shiny
and Python, as well as the build tools pulled in by the pinned R recipe.
The Linux archive omits files owned exclusively by the compiler, linker,
headers and sysroot packages. It preserves those packages in the build
inventory with `build_only` provenance and includes the runtime libraries.
The Explorer uses a separate environment from the full analysis workflow.

| Runtime package | Linux x86-64 | Windows x64 |
|---|---|---|
| CPython for the process supervisor | `python 3.11.15 hd63d673_0_cpython` | `python 3.11.15 hb12b558_2_cpython` |
| R for the existing viewer | `r-base 4.5.2 hc038350_1` | `r-base 4.5.3 h88064f4_9` |
| Shiny for the interface and HTTP service | `r-shiny 1.13.0 r45h785f33e_0` | Same build |
| ggplot2 for plots and PDF exports | `r-ggplot2 4.0.3 r45h785f33e_0` | Same build |
| pheatmap for heatmaps | `r-pheatmap 1.0.13 r45hc72bb7e_1` | `r-pheatmap 1.0.13 r45hacb3a79_2` |

- [Linux archive inventory](https://github.com/prangelab/omnomnomics/blob/main/locks/linux-64/omnomnomics-explorer.packages.json) records 146 archives from the existing project lock.
- [Windows archive inventory](https://github.com/prangelab/omnomnomics/blob/main/locks/win-64/omnomnomics-explorer.packages.json) records 128 archives. Its SHA-256 is `1c69ad00c29e9a15155b89db1a375cd4cd3573e3afe4997535d69feb0560e2f5`. It was solved for `win-64` with Conda 25.9.1 and libmamba on 14 December 2026 using only Conda-forge. Koen approved the exact inventory for the isolated Windows test VM on that date.

## Native build

Use an x86-64 guest reserved for this build, with a reviewed Conda tool
and Python 3.9 or later for the build scripts. Linux also needs the
guest's C compiler. Reserve a fresh working directory and check active
Conda configuration and package-source overrides before creating the
prefix. Use an empty configuration and a private extracted-package cache.

1. Run `python desktop/portable/prepare_runtime.py --target <target> --archives <archive-directory> --explicit <offline-spec>`.
   In the dedicated build environment, add `--fetch` to retrieve missing
   archives from their reviewed URLs. The script checks every SHA-256
   before writing the ordered offline installation file.
2. With the guest's Conda tool and `CONDA_PKGS_DIRS` set to the private
   cache, run `conda --no-plugins create --offline --yes --solver classic --prefix <new-prefix> --file <offline-spec>`.
   Keep the archives and extracted cache for provenance. Use separate
   paths for the source checkout, build prefix, archive cache and output.
3. Run `python desktop/portable/build_bundle.py --target <target> --prefix <new-prefix> --archives <archive-directory> --cache <private-cache> --output <output-directory>`.
   The build checks the installed package set and archive hashes before
   staging the app, runtime and upstream notices. It writes one archive
   and its SHA-256 file. Target values are `linux-64` and `win-64`.
4. On macOS, run `python desktop/portable/bundle_icons.py <archive> <output-directory>`
   to add the browser icon and platform menu shortcut. The output directory
   must differ from the original archive's directory. The tool verifies the
   modified archive and writes its SHA-256 file.

The Debian 12.15 x86-64 build uses Conda-forge's Micromamba
`2.3.3-0` from
`https://conda.anaconda.org/conda-forge/linux-64/micromamba-2.3.3-0.tar.bz2`
with SHA-256 `e7274528ceb9c20d048a428d6c22d7e02e268f8ffb762c4c365422347c8b8ba2`.
Extract only `bin/micromamba` after verification. Use
`micromamba --no-rc create --offline --yes --prefix <new-prefix> --file <offline-spec>`
with a dedicated `MAMBA_ROOT_PREFIX`. The builder's `--cache` points
to that root's `pkgs` directory. When the guest lacks a system C compiler,
pass `--cc <new-prefix>/bin/x86_64-conda-linux-gnu-gcc` to use GCC
15.2.0 from the reviewed Linux lock.

The Windows test guest uses Conda-forge's Micromamba `2.3.3-0` from
`https://conda.anaconda.org/conda-forge/win-64/micromamba-2.3.3-0.tar.bz2`
with SHA-256 `df531329cb3dd59d93f569bb597c715cc8ac239144718b5c530ca325d5d2e42d`.
The isolated tool directory contains the verified executable and the
Visual C++ runtime DLLs from the pinned `vc14_runtime` and `vcomp14`
archives. The guest verifies all 128 archives before invoking Micromamba
with a local explicit file and `--offline`. The build media carries the
archives in a tar file to preserve names longer than Joliet permits.
When transferring a reduced source snapshot, include
`omnomnomics-explorer.packages.json` and `omnomnomics-explorer.explicit.txt`
from both `locks/linux-64/` and `locks/win-64/`. The shared unit test
verifies both runtime locks on each build host.

## Checks and acceptance

- **Local Mac development checks passed on 14 December 2026.** Seven
  portable supervisor and bundling tests and four shared plot tests
  passed. The Linux launcher passed C syntax and warnings checks with
  Apple Clang. JavaScript and R syntax checks passed.
- **Local browser smoke passed with an existing macOS R environment.**
  The launcher loaded genuine Beast Salmon results, showed
  `treated_vs_control` and its volcano plot, exported a one-page PDF and
  exited via **Stop Explorer**. The project and staged viewer also worked
  from paths containing spaces. In another session, the Overview rendered
  on first load, a missing path produced a readable error, the launcher
  switched to the paired Alignment project and exported a filtered TSV,
  and closing the last tab led to launcher exit code 0. With the filters
  set to adjusted p-value at most 1 and feature `gene000`, the exported
  row matched all six numeric columns of the original Alignment table.

### Linux x86-64 candidate

The archive is `build/desktop-portable/linux-64/Omnomnomics-DE-Explorer-linux-64.tar.gz`
in the main project checkout. Size is 232,703,412 bytes. The guest and
the host both verified SHA-256
`92f5e4376007ccbd4b3ea0950fee9862f3c7de891393619b58304f6230317802`.
The launcher is an x86-64 ELF executable. The archive includes Python
3.11.15 and R 4.5.2. The `validation/` subdirectory alongside the
archive contains the test logs and offline verification scripts.

| Acceptance check | Observed on 14 December 2026 |
|---|---|
| Debian 12.15 native build | Micromamba verified 146 pinned packages. The native GCC-compiled launcher and all eight portable tests passed. |
| Relocation and offline startup | Ran the extracted archive from `Installed Explorer` with a fresh HOME, after moving away the build prefix, in a network namespace with only loopback. The exact bundled Python and R executables ran. The backend rejected a foreign Host and exited cleanly on supervisor termination. |
| Native browser startup and automatic shutdown | The Linux launcher opened the existing Debian Chromium 156.0.8078.149 in a headless test profile via its browser invocation. The browser authenticated. Closing Chromium stopped the backend and launcher with exit 0. |
| Results contracts offline | Both genuine RNA projects from Beast and synthetic ATAC peaks and ChIP gene bodies were discovered from the relocated Linux runtime. All four resolved heatmap IDs and produced valid, one-page volcano PDFs. |
| Interactive Explorer | The Mac browser used the live Debian backend through a loopback-only connection. Salmon PCA, heatmap and volcano rendered. With only one selected gene, the heatmap displayed the one-match explanation. Loosening the filters rendered 50 features across four samples. The same session rejected a missing path and switched to ATAC and ChIP, showing their contrasts and volcano plots. |
| Browser exports and stop | The 10,774-byte Salmon volcano PDF was valid. The filtered TSV row for `gene000` matched all six numeric values in the source result, including log2 fold-change 2.24138269196067. **Stop Explorer** exited the Debian launcher with code 0. |
| Read-only results and process cleanup | The SHA-256 snapshot of all 261 input files stayed identical. The tested bundle left no Explorer processes running. |

The [later Linux distribution test](../de-explorer-macos/DISTRIBUTION.md#dubbelkliktest-in-debian)
covers double-click in ROX-Filer with the updated package. Testing a
second Linux distribution remains open.

### Windows x86-64 candidate

The archive is `build/desktop-portable/win-64/Omnomnomics-DE-Explorer-win-64.zip`
in the main project checkout. Size is 599,456,388 bytes. The guest and
host both verified SHA-256
`c42660e1dde8905976ddfc47348a0c76da433f5be022969441d6dc2a5684cd24`.
The archive includes x86-64 Python 3.11.15 and R 4.5.3. See
`validation/BUILD-CHECKPOINT.md` alongside the archive for the build
logs and acceptance record.

| Acceptance check | Observed on 15 December 2026 |
|---|---|
| Windows 11 LTSC x64 guest | Installed and verified all 128 pinned packages offline. Six unit tests passed and the two Linux symlink tests were skipped. The archive passed its ZIP integrity test. |
| Isolated runtime | Ran from an extracted directory with spaces after renaming the build prefix, with neither Conda nor Rscript on PATH. The bundled runtime discovered both RNA result sets and the synthetic ATAC and ChIP projects and generated four valid volcano PDFs. |
| Edge launch and project switching | Double-clicking the packaged CMD in File Explorer started the loopback backend and opened Edge. An invalid path reported an error. The same browser session loaded Salmon, Alignment, ATAC and ChIP. |
| Interactive plots and settings | Salmon rendered PCA, volcano and heatmap. The initial heatmap explained why one match was insufficient. Relaxing the adjusted p-value filter yielded a heatmap with ten rows and four sample columns. ATAC rendered the two Hallmark terms in its enrichment fixture. ChIP accepted a new palette and showed the updated group colours. |
| Downloads and shutdown | Edge downloaded a valid 4,735-byte Salmon volcano PDF and the filtered TSV. All six numeric values for `gene000` matched the source. **Stop Explorer** closed the backend connection and left no Explorer Python or R process. All 129 input files kept their original hashes. |

This Windows candidate was tested in an emulated x86-64 guest. A physical
Windows installation and SmartScreen behaviour for a downloaded archive
remain acceptance checks.

### Windows startup feedback retest, 16 December 2026

The Windows ZIP in `build/desktop-portable-startup/win-64/` has SHA-256
`6ad07fe63f2cf71ebf19022d8ca33908c09d6a7fb2e3198683c1ed831ec0362f`.
The host compared all 18,989 archive entries with the PROGENy candidate.
Only the Python supervisor, R startup script, CMD launcher and README
changed. The 128 runtime packages matched the reviewed inventory.
The startup window uses the already bundled Conda-forge Python 3.11.15
and Tcl/Tk 8.6.13. The Windows timeouts are 240 seconds each for backend
startup and browser connection. Ten portable unit tests passed.

Windows 11 LTSC x64 build `10.0.26100.10251` in UTM confirmed the ZIP
checksum with CertUtil, extracted it into `Installed Explorer` and invoked
the standard CMD launcher. The startup window displayed the R and Shiny
phases, elapsed time and a Cancel button. It remained responsive past
228 seconds and closed after Edge connected. From the CMD start to the
listener took 4 minutes 43 seconds in the guest. The R log records 85.3
seconds from the start of loading Shiny to loopback readiness and 67.6
seconds from readiness to browser connection. The synthetic project opened
with four samples and contrast `B_vs_A`. Volcano showed five valid points
from six rows while the table filter selected one. Edge downloaded the
new volcano PDF and rendered the local file. PROGENy showed TGFb (+7.35),
MAPK (+7.08) and JAK-STAT (−3.85) in signed order. After **Stop Explorer**,
Rscript and Rterm were absent and the loopback connection was refused.
A second launch by double-clicking in File Explorer brought the startup
window to the foreground automatically. Cancel closed it during Shiny
loading and left neither Rscript nor Rterm running.
Physical Windows x64 and SmartScreen checks remain open.
