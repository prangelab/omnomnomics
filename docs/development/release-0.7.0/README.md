# Omnomnomics 0.7.0 release candidate

The author publishes tag `0.7.0` on the release metadata commit. Use
[RELEASE_NOTES.md](RELEASE_NOTES.md) for the GitHub release description and
upload the verified files listed in the handoff's `SHA256SUMS`.

## Release assets

| Asset | Purpose |
| --- | --- |
| `omnomnomics-0.7.0-py3-none-any.whl` | Python package and packaged workflows |
| `omnomnomics-0.7.0.tar.gz` | Source, desktop build scripts and pinned inputs |
| `omnomnomics-0.7.0-linux-64-locks.tar.gz` | Environment locks, provenance and verification scripts |
| `Omnomnomics-DE-Explorer-macos-arm64.dmg` | Signed and notarized Apple Silicon app |
| `Omnomnomics-DE-Explorer-linux-64.tar.gz` | Standalone Linux x86-64 Explorer |
| `Omnomnomics-DE-Explorer-win-64.zip` | Standalone unsigned Windows x64 Explorer |
| `omnomnomics-0.7.0-validation.json` | Asset identities and validation scope |
| `SHA256SUMS` | SHA-256 for the seven payloads |

## Validation scope

Local executor end-to-end RNA, ATAC and ChIP evidence is in the
[Beast validation record](../local-execution/BEAST_VALIDATION.md).
The [Salmon development record](../rna-transcript-quantification-plan.md)
covers the optional RNA engine and matched alignment comparison.

The three desktop packages are the previously accepted viewer builds. The
macOS DMG was tested on a second physical Apple Silicon Mac under a
standard account. Linux and Windows were tested in x86-64 UTM guests.
The [desktop distribution record](../de-explorer-macos/DISTRIBUTION.md)
distinguishes launch, plotting, export, shutdown and OS trust checks.
The Mac app retains its independent version `0.1.0`. Windows SmartScreen
reputation for a public download and physical Windows/Linux testing remain
outside the observed scope.

The final handoff records fresh wheel/sdist smoke tests and archive hashes.
It does not represent a new clean reconstruction of the full Linux
environment or a full pipeline run at the release metadata commit.
