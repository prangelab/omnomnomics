# Differential Explorer

The Differential Explorer is a packaged Shiny application for browsing completed
RNA, peak, gene-body, and genomic-bin differential result trees.

## Standalone desktop download

Download the package for your platform from the [v0.7.1 release](https://github.com/prangelab/omnomnomics/releases/tag/v0.7.1).
[SHA256SUMS](https://github.com/prangelab/omnomnomics/releases/download/v0.7.1/SHA256SUMS) lists the download checksums.
The packages come with the Explorer runtime. Keep the results on a local disk
or a mounted drive. Open the project folder containing `DE_calling`, or open
`DE_calling` directly.

| Platform | Download | Start the Explorer |
| --- | --- | --- |
| macOS 13 or later, Apple Silicon | [DMG](https://github.com/prangelab/omnomnomics/releases/download/v0.7.1/Omnomnomics-DE-Explorer-macos-arm64.dmg) | Open the DMG, drag the app to Applications and use **File → Open Project** or drop a project folder into the window. |
| Windows x64 | [ZIP](https://github.com/prangelab/omnomnomics/releases/download/v0.7.1/Omnomnomics-DE-Explorer-win-64.zip) | Extract the entire ZIP and open **Omnomnomics DE Explorer.cmd**. The unsigned launcher may show a publisher warning. The startup window shows progress until the default browser connects. |
| Linux x86-64 | [tar.gz](https://github.com/prangelab/omnomnomics/releases/download/v0.7.1/Omnomnomics-DE-Explorer-linux-64.tar.gz) | Extract the tar.gz with a tool that preserves executable permissions and open **Omnomnomics DE Explorer**. The default browser opens the local viewer. |

PDF and TSV exports use the Mac save dialog or the browser's download
settings. On Linux and Windows, **Stop Explorer** or closing the last Explorer
tab ends the local backend. The desktop packages open existing results. To
generate results, install the [pipeline environment](../getting-started/installation.md).

## Browse an analysis

1. Open a completed project folder or its `DE_calling` folder. On macOS, use
   **File → Open Project**. In the browser on Windows or Linux, enter the path
   under **Project** and select **Load project**. Then choose an **Analysis**
   and **Contrast** in the sidebar.
2. Start in **QC** to inspect the PCA and sample-distance heatmap. In
   **Settings**, choose a metadata column under **Sample grouping** and select a
   palette preset, a custom gradient, or individual group colours. The colours
   are shared by PCA, boxplots, and heatmap annotations that use that grouping.
   Use **Point size** to adjust the PCA symbols. The heatmap settings control
   cell size and grid lines.
3. In **DE Table**, use the adjusted p-value and fold-change filters or search
   for a feature. **Heatmap** and **Boxplots** use the filtered features.
   Add metadata annotations in **Heatmap** or choose **Top N** or
   **Custom features** in **Boxplots** to display several features at once.
   **Volcano** shows all features with usable plot values and has its own
   significance cutoffs.
4. Open **Enrichment** to see separate ORA plots for up- and downregulated
   features and separate GSEA plots by collection. When available, decoupleR
   shows signed regulator activity for the contrast. Enable **Include decoupleR
   all-genes outputs** to view the sample-level activity heatmaps.
5. Use **Download Filtered TSV** in **DE Table** to export the filtered rows or
   the PDF button in a plot tab to export the figure.

## Command-line launcher

From the main environment:

```bash
omnomnomics de-app --project-dir /path/to/project_or_DE_calling
```

From the lightweight workstation environment:

```bash
micromamba activate omnomnomics-explorer
omnomnomics-de-app --project-dir /path/to/project_or_DE_calling
```

The launcher imports only Python standard-library modules and starts the packaged
Shiny application. The Explorer environment intentionally excludes Snakemake,
Slurm, aligners, and peak callers.

Keep the Explorer environment and application code on the same omnomnomics
release as the result project to avoid schema mismatches.
