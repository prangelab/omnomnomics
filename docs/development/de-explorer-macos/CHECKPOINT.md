# Eerste werkende macOS-app, 10 december 2026

## Lokaal openen

De gewone ontwikkelapp staat in `build/desktop/Omnomnomics DE Explorer.app`
vanaf de repositoryroot. Deze arm64-build gebruikt de Rscript van de bestaande
omnomnomics-macos-test-omgeving. De executable heeft SHA-256
`f3b741238245979348813dc6b75b5aa34d7f33f700f043b33ae8097a73ec2fdc`.
De build gebruikt de geïnstalleerde Apple Swift 6.4.2, AppKit en WebKit.
De deployment target is macOS 13. De uitgevoerde GUI-test draaide op macOS
27.2.1 (26B131), Apple Silicon.

Bouw vanuit de repository naar een nieuwe doelmap:

```bash
EXPLORER_RSCRIPT="$HOME/miniconda3/envs/omnomnomics-macos-test/bin/Rscript" \
  bash desktop/macos/build.sh build/desktop-local
```

Open de app in Finder en kies **Open Project…**. Via **File → Open Recent**
kan een eerder geopend project opnieuw worden geladen. Gebruik de bestaande
downloadknoppen in de Explorer en kies een bestemming buiten DE_calling.

## Bewijs van het omschakelpunt

- De variant met ingeschakelde GUI-testdriver is na het bouwen gekopieerd naar
  `build/desktop-verification/Moved Explorer 9aoi23kq/Omnomnomics DE Explorer.app`.
  Die app opende het echte project `~/Projects/HME project/Experiments/KDMC_KO_human_RNA`
  via dezelfde openProject-functie als de mapkiezer. Dit was een lokale
  onderzoeksresultaatmap. Er is geen nieuwe analyse uitgevoerd.
- In het eigen WKWebView-venster leverde het contrast KD24_C_vs_KD24_L een
  volledig geladen volcano-afbeelding van 1504 × 1120 pixels. De Shiny-download
  liep via WKDownload naar NSSavePanel. De native Save-knop is via de
  toegankelijkheidsinterface bevestigd. De automatische bevestiging in de
  testdriver is op deze macOS-versie onvoldoende.
- Het bestand `build/desktop-verification/Moved Explorer 9aoi23kq/volcano-50504DB2-8547-4536-84C4-5D36F1B10D8E.pdf`
  is een PDF van één pagina, 576 × 432 pt, 341513 bytes, SHA-256
  `3fcb74efafd6f7353331a8ce4a4a484f42e9ccd8da2c9b6c0d9343d3de22c021`.
  De lokale log staat in dezelfde map. Na normale app-terminatie controleerde
  de externe test dat R-PID 62895 verdwenen was. De sessiemap is opgeruimd.
- tests/test_shiny_app_discovery.R slaagde voor genes, peaks, gene_bodies en
  bins met behoud van manifestpad en factorrichting. Alle drie bestaande
  test_explorer_plot_controls.py-tests slaagden. Voor ChIP en ATAC gaat dit om
  synthetische bestandscontracten. De oorspronkelijke tijdelijke novembermap
  bevatte bij inventarisatie alleen een venv-restant. In de doorzochte lokale
  projectmappen en Data_SSD is alleen de genoemde echte RNA-boom gevonden.
- De normale build heeft een geldige ad-hoc-handtekening volgens
  codesign --verify --strict. De sandboxinspectie rapporteerde nul geldige
  signingidentiteiten. Beschikbaarheid van Developer ID in de inlogsleutelhanger
  moet in de juiste ondertekencontext worden vastgesteld.

## Wijzigingen met beginregels

| Bestand | Regel | Gedrag |
| --- | ---: | --- |
| desktop/macos/main.swift | 4 | AppKit-venster, menu, mapkiezer, recente projecten en WebKit. Export vanaf regel 139, afsluiten vanaf regel 209. |
| desktop/macos/Backend.swift | 10 | R-proces, geïsoleerde tijdelijke map, readiness, foutafhandeling en afsluiten. |
| desktop/macos/launch.R | 1 | Gedeelde discovery en Shiny-app, sessiecookie en loopback-listener. |
| desktop/macos/build.sh | 1 | Lokale staging, arm64-compilatie en ad-hoc-ondertekening. |
| desktop/macos/Info.plist | 1 | Ontwikkelbundle en minimumtarget. |
| desktop/macos/tests/Smoke.swift | 6 | Testdriver voor een live project, plot en export. |
| desktop/macos/tests/run_gui.py | 1 | Verplaatste testapp, PDF- en procescontrole. |
| src/omnomnomics/workflow/R/de_shared/io.R | 118 | Manifestlabels blijven mapnamen. Op regel 140 blijven ontdekte bestandspaden beschermd tegen kolomnaamconflicten. |
| src/omnomnomics/workflow/R/shiny_app/app.R | 3 | Lokaal resourceprefix voor dezelfde Explorer-CSS en JS. |
| src/omnomnomics/workflow/R/shiny_app/modules/mod_project_loader.R | 3 | De desktop gebruikt de native projectkeuze. Vanaf regel 25 gebruikt de server de al ontdekte projectindex. |
| docs/development/de-explorer-macos/README.md | 1 | Architectuur, schema, dependencygrenzen en faseplan, vastgelegd vóór implementatie. |
| docs/development/de-explorer-macos/CHECKPOINT.md | 1 | Resultaten, bouwinstructie en overdracht. |

## Resterend voor de Sol-fase

1. Bundel een afzonderlijke, gepinde arm64-R-runtime met native en R-packageclosure,
   archiefprovenance en licenties. Vervang development-rscript in de distributie.
   In deze ronde zijn geen packages geïnstalleerd of bijgewerkt. Shiny meldt dat
   het package onder R 4.4.3 is gebouwd; de gebruikte bestaande runtime is 4.4.1.
2. Test mapkiezer, recents, opeenvolgende opens, onvolledige projecten, ontbrekende
   bestanden, symlinks, exports bij overschrijven/annuleren en TSV-inhoud.
   Controleer numerieke waarden, features en coëfficiëntrichting op bestandsniveau.
   Test afgebroken starts, een bezette poort, downloads tijdens sluiten en
   opruimen na een crash. Bij de eerste crash van de testdriver bleef een
   tijdelijke sessiemap achter. Maak het voor de testdriver mogelijk de
   bewaardialoog betrouwbaar interactief te bevestigen.
3. Verifieer relocatie, hardened runtime, signing van nested code met Developer ID,
   DMG, notarization en stapling. Voer Gatekeeper- en schone-account/machinetests
   uit. Geen van deze distributiechecks is al geslaagd verklaard. De lokale echte
   projectgegevens en geëxporteerde figuur horen niet in de distributie.

## Bestaande ontwikkelruntime

Onderstaande upstream-archiefhashes komen uit de geïnstalleerde Conda-records. De uitgever is conda-forge. Dit is een inventaris van de direct gebruikte componenten; de distributiefase verifieert de volledige closure. later is al een vereiste import van Shiny en verzorgt de procescontrole.

| Archief | SHA-256 |
| --- | --- |
| [r-base-4.4.1-hb9a706f_12.conda](https://conda.anaconda.org/conda-forge/osx-arm64/r-base-4.4.1-hb9a706f_12.conda) | `5119b6f5c25fa3853912d84fd9ab566669b04824517818b7d77a4e9bc7f56855` |
| [r-shiny-1.13.0-r44h785f33e_0.conda](https://conda.anaconda.org/conda-forge/noarch/r-shiny-1.13.0-r44h785f33e_0.conda) | `080a0bf20220f0e7f1f4c3bd23d1fc2e14b0eb1463529206e428cbaa108f3894` |
| [r-pheatmap-1.0.13-r44hc72bb7e_1.conda](https://conda.anaconda.org/conda-forge/noarch/r-pheatmap-1.0.13-r44hc72bb7e_1.conda) | `a2660ca947c064d142a7240fb95e890a0b7fc86a54bdf67dcbe1c141270d5197` |
| [r-ggplot2-4.0.3-r44h785f33e_0.conda](https://conda.anaconda.org/conda-forge/noarch/r-ggplot2-4.0.3-r44h785f33e_0.conda) | `56e4cf8d4d759af520c372ce229cc0e732377c641682cb0eaae620e15856116f` |
| [r-later-1.4.8-r44h1380947_0.conda](https://conda.anaconda.org/conda-forge/osx-arm64/r-later-1.4.8-r44h1380947_0.conda) | `e526320fe09d33bd459b2c87cef0dc5e67b6409de6b84a3e6b51737d5bb2dcc6` |
