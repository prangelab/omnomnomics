# Installation

For reproducible analyses, use a specific stable release and its matching Linux
environment locks. Use `main` for development and testing changes since the
release. GitHub's **Latest** label points to a release; it does not select the
latest commit on `main`. Record the exact version, commit and environment locks
with each analysis. Published release tags and assets are kept unchanged when
development continues.

## Locked Linux environments

This is the recommended installation route for the stable release.
The [0.6.1 release](https://github.com/prangelab/omnomnomics/releases/tag/0.6.1)
includes complete Linux x86-64 environment locks. Installed artifacts and
regressions passed; see the
[validation scope](../development/release-0.6.1/README.md).
Clone the release tag to obtain its matching locks and helper scripts:

```bash
git clone --branch 0.6.1 https://github.com/prangelab/omnomnomics.git
cd omnomnomics
git rev-parse HEAD
# Expected: 61d47d66b828837747c7e445563db8a54da4b5f9
```

In an existing checkout, save any local changes before using
`git fetch origin tag 0.6.1` and `git checkout 0.6.1` instead.

Review [lock provenance](https://github.com/prangelab/omnomnomics/blob/0.6.1/locks/linux-64/package_provenance.tsv)
and the separately recorded annotation payloads before installation.

After cloning the repository, choose a new environment root on storage
appropriate for software installations, then create the isolated components:

```bash
OMNOM_ENV_ROOT=/absolute/path/to/omnomnomics-environments
bash scripts/create_locked_environment.sh main "$OMNOM_ENV_ROOT/main"
bash scripts/create_locked_environment.sh idr "$OMNOM_ENV_ROOT/idr"
bash scripts/create_locked_environment.sh spp "$OMNOM_ENV_ROOT/spp"
micromamba activate "$OMNOM_ENV_ROOT/main"
python -m pip install --no-deps --no-build-isolation --no-index .
bash scripts/link_locked_helpers.sh "$OMNOM_ENV_ROOT/main" \
  "$OMNOM_ENV_ROOT/idr" "$OMNOM_ENV_ROOT/spp"
```

The creation script verifies the lock checksums, refuses to modify an existing
prefix, checks the complete installed Conda inventory, loads required R
namespaces and verifies Python dependency consistency. Helper linking also
verifies all three inventories. Normal pipeline runs activate only the main
environment. The full pipeline requires Slurm; the environment locks alone do
not configure the cluster or install reference data.

The locks are platform-specific and do not establish macOS or Windows support.
The ordinary YAML specifications below are useful for development and other
platform investigations, but re-solving them does not reproduce the locked
release environment.

The Python package keeps PyYAML as a core requirement so its CLI and Explorer
can run in the small environment. The `pipeline` extra declares genomepy,
pysam and deepTools. They are already present in the main Conda environment;
the Explorer does not require those workflow dependencies. For Python-only
development installation outside the managed environment, select
`python -m pip install '.[pipeline]'`; this does not supply the external HPC
tools or replace the supported Conda environment.

## Development version

The `main` branch can contain changes that have not passed full release
validation. Clone it explicitly, create the development environment, and install
the package in editable mode:

```bash
git clone --branch main https://github.com/prangelab/omnomnomics.git omnomnomics-dev
cd omnomnomics-dev
micromamba env create -f environment.yml
micromamba activate omnomnomics
python -m pip install -e .
```

The supplied environment is the supported source of Snakemake and workflow tool
versions. Omnomnomics does not require a `conda` executable for rule execution;
the environment is created and activated with Micromamba before the controller
is submitted.

## CollecTRI reference data

The locked main-environment installer prepares the pinned human and mouse
CollecTRI snapshots. After an editable install or an incomplete download, the
Omnomnomics CLI prepares missing snapshots on the submitting machine when
the run requests differential analysis with the decoupleR TF network enabled.
The files are downloaded from OmniPath and verified with SHA-256 before they
enter the cache. DE jobs read the local
snapshot for their organism. No OmniPath connection is needed for CollecTRI
on the worker. The R log records the source, checksum and complex handling.

For offline sites, prepare the references on a machine that can reach OmniPath
and place the cache on a filesystem readable by the controller and workers.
The default is `$XDG_DATA_HOME/omnomnomics/collectri` or
`~/.local/share/omnomnomics/collectri`. Set `OMNOMNOMICS_COLLECTRI_DIR` to use
a different location. The same command accepts `--source-directory` with
official `interactions_collectri_9606.tsv.gz` and
`interactions_collectri_10090.tsv.gz` files copied from a connected machine.

```bash
omnomnomics collectri install
```

These are static TF-target snapshots, with CollecTRI evidence and the existing
decoupleR ULM scoring. The separate online TF–miRNA table is outside their
scope. The snapshots use OmniPath's academic data terms. Each contributing
resource retains its own terms. Set `enrichment.decoupler.run_tf_network` to
`false` in the DE configuration if the network is unsuitable for your use.
If the reference is unavailable, the run reports the problem and skips
TF activity. Other enrichment results can still be generated.
[OmniPath resource licences](https://omnipathdb.org/info#collectri).

## Optional companion environments

Default narrow ATAC/ChIP analysis uses IDR. Install its isolated helper
environment once:

```bash
bash scripts/install_idr_helper.sh
```

SPP cross-correlation QC is optional and uses a second helper environment:

```bash
bash scripts/install_spp_helper.sh
```

Both installers use the Linux release locks and expose wrappers to the main
environment. An existing helper environment is reused only when its complete
inventory matches the lock; a mismatch stops installation without updating it.
Normal runs still only require `micromamba activate omnomnomics`. For custom
environment prefixes, use the explicit locked-creation and linking commands
above instead of the named-environment helpers.

## Differential Explorer only

For a standalone macOS, Windows or Linux viewer, see the
[desktop downloads](../guides/differential-explorer.md#standalone-desktop-download).
For a command-line installation of the viewer, use the lightweight environment:

```bash
micromamba env create -f environment.explorer.yml
micromamba activate omnomnomics-explorer
python -m pip install --no-deps --no-build-isolation .
omnomnomics-de-app --project-dir /path/to/project_or_DE_calling
```

Use `environment.explorer.yml` from the same release that produced the results.
The Linux Explorer release lock can instead be created with
`bash scripts/create_locked_environment.sh explorer /absolute/path/to/new/explorer`.
Activate that prefix and install the application code as shown above. Explorer
installation and application startup are checked separately from the pipeline.

## Site configuration

Copy the packaged template to the user configuration directory and edit the
cluster-specific values:

```bash
mkdir -p "${XDG_CONFIG_HOME:-$HOME/.config}/omnomnomics"
cp src/omnomnomics/workflow/config/site.yaml \
  "${XDG_CONFIG_HOME:-$HOME/.config}/omnomnomics/site.yaml"
```

The search order is:

1. `--site-config PATH`
2. `$XDG_CONFIG_HOME/omnomnomics/site.yaml`
3. `~/.config/omnomnomics/site.yaml`
4. the packaged site defaults

The packaged cluster defaults target the
[SURF Snellius national supercomputer](https://servicedesk.surf.nl/wiki/spaces/WIKI/pages/30660184/Snellius).
Before running on another HPC system, review
[Configuration](../operations/configuration.md) and provide a site configuration
for that environment.
