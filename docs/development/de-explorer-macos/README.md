# Differential Explorer for macOS

## Architecture map, 10 December 2026

Baseline c040770, Python package 0.6.1. The desktop entry point consumes
completed results. The following boundaries determine its resource list.

| Layer | Responsibility and integration boundary |
| --- | --- |
| Python entry points | pyproject.toml exposes cli.main and de_app.main. The former resolves workflow/site/run config, site overrides, selected public steps, per-run provenance and controller submission. The latter passes a resolved project in OMNOMNOMICS_DE_APP_PROJECT to Rscript and shiny::runApp. |
| Input preparation | metadata and de_config resolve sample columns, grouping, models and contrasts. library_manifest, preprocessing, chip_inputs, chip_analysis, chromosomes and peak_annotation handle library identity, controls, counts and genomic features. genomes, helpers and storage cover reference setup, track colors and retention. These are producer-side modules. |
| Workflow | Snakefile.smk selects packaged rules, stages and durable dependencies. chip_preparation and chip_analysis supply ChIP libraries, testing regions and control-aware counts. Trimming through alignment, BAM/QC, coverage, hubs, peaks and counts feed RNA 12.call_DE or chromatin 15.call_DE_chrom (internal rule filenames). The two de_core R templates fit models and write contrast/QC/enrichment results. 16.analyze_peaks_de interprets differential sets and produces separate signal/motif summaries. The viewer never executes rendered project scripts. |
| Viewer | workflow/R/shiny_app/app.R composes project loader, analysis selector, settings, DE table, volcano, heatmap, boxplots, QC and enrichment modules. www contains local style and the color input binding. de_shared supplies file discovery, table filters, plotting, clustering inputs, sample colors and enrichment readers. Both frontends must consume these exact source directories. |
| Distribution boundaries | Setuptools/MANIFEST.in ships workflow assets. IDR, SPP, HOMER helpers, Trimmomatic JAR/adapters, hub color tables and external aligners belong to the pipeline. R_code_demo is historical example material. The generated documentation site and validation outputs are outside the desktop runtime. |
| Verification | tests/test_shiny_app_discovery.R covers all four feature suffixes. test_de_app_launcher.py checks the browser launcher; test_explorer_plot_controls.py exercises palettes, direction-aware enrichment and PCA. Package, step mapping, config, metadata, ChIP, retention and post-DE tests protect producer contracts. scripts/release validates Python distributions and Linux environment locks. A native GUI test must additionally exercise Shiny's live session, the rendered image, a real download and process exit. |

## Result contract

- Accept a project containing DE_calling, or DE_calling itself. io.R requires metadata_derived.tsv and the shared qc directory. Each non-hidden analysis directory is discovered by contrast_plan.tsv, contrast_summary.tsv or a nested differential table.
- The authoritative label is contrast_label in contrast_plan.tsv. If absent, directory discovery applies. Each contrast's table is named LABEL.diff_SUFFIX.DESeq2.txt under LABEL/. The suffix is genes, peaks, gene_bodies or bins. Preserve feature IDs, numeric values and manifest numerator, denominator and coefficient fields. A positive coefficient follows the named model coefficient.
- Table filtering uses padj, log2FoldChange, optional baseMean and feature search. QC, heatmap and boxplots use existing qc tables including vst_matrix.tsv. Enrichment reads clusterProfiler ORA/GSEA TSVs and decoupler activity tables. Optional files may be absent. Preserve the existing download handlers for filtered TSVs and PDFs.
- Use only the selected directory for desktop discovery. The native shell owns project selection, recents and explicit export destinations. Project scripts, app startup profiles and remote web content are outside the input contract.

## Runtime and staged implementation

1. Build the arm64 AppKit/WebKit shell with Apple's installed Swift compiler. Start one owned R process per open, require backend readiness, pin the web view to its origin, place temporary state outside the bundle, and pass downloads to a native save panel. Use the existing omnomnomics-macos-test R only for development. It contains R 4.4.1, shiny 1.13.0, ggplot2 4.0.3 and pheatmap 1.0.13. coloRspacer is optional through the existing base-R fallback. No dependency installation is needed for this phase.
2. Exercise an existing RNA result tree, plot and export in the actual app, then verify termination. Record the artifact, evidence and limits in CHECKPOINT.md and hand off to gpt-6.1-sol/high. Use synthetic chromatin contracts where accepted result folders are unavailable.
3. Build a separately pinned arm64 desktop runtime closure. environment.explorer.yml declares the R roots. locks/linux-64 and scripts/release show the provenance format and verification approach. Record publishers, archive hashes, transitive packages, native linkage and licenses before acquiring components. Exclude Python, pipelines and model-fitting packages. Validate relocated Mach-O install names, R paths, resources and writable cache paths.
4. Sign nested code inside-out, then the app with hardened runtime. Verify, create/sign DMG, notarize via a local keychain profile and staple. Test the quarantined download and Gatekeeper from a clean account or machine. Record exact OS/architecture and distinguish each completed check from pending checks. Publication stays manual.
