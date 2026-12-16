# Beast RNA-resultaten in de macOS Explorer

De GUI-acceptatie voor Salmon en alignment is op 14 december 2026 geslaagd.
Beide archieven komen uit de geslaagde Beast-fixture op pipelinecommit
`ce3691ab5f3acef499e0e18323958403675d3ce4`. De Beast-verifier registreerde
`PASS` voor `control_1`, `control_2`, `treated_1` en `treated_2`.

## Geteste app en invoer

- Finder-bundel `build/desktop-signed/Omnomnomics DE Explorer.app`, versie
  `0.1.0` build `1`, Developer ID-kandidaat met hardened runtime en gebundeld R.
  App-executable SHA-256
  `cf817db39485252f0a60cdc4a4d099e704cf04325a6b54d0644c26fd993e5c6a`.
  Apple Silicon, macOS 27.2.1 (`26B131`).
- De vier geleverde SHA-256-controles slaagden vóór en na gebruik. Beide
  ZIP-integriteitscontroles slaagden. De projectkopieën stonden tijdelijk in
  `Salmon/DE_calling` en `Alignment/DE_calling`, met `metadata_derived.tsv`,
  `qc/` en `results/` direct onder `DE_calling/`.
- SHA-256 `salmon.results.zip`
  `b49bf69cfbc2b324c2f331e5a4fb292becf3637e1db44e9c5a514e63480f0eb2`.
- SHA-256 `alignment.results.zip`
  `450a94d4f2b55a4f3fbb1a009c4e26306fb1788db3bd331c38d87c4b55c5adf6`.

## Geobserveerde GUI-uitkomst

| Controle | Salmon | Alignment |
| --- | --- | --- |
| Open Project… | Geopend via de macOS-mapkiezer | Daarna geopend in hetzelfde venster |
| Contrast en richting | `treated_vs_control`. Positieve log2FC betekent hoger in treated. | Dezelfde richting |
| Monsters en PCA | Vier verwachte sample-ID's. PCA gerenderd voor vier monsters. | Vier verwachte sample-ID's uit acht metadata-rijen voor technische lanes. PCA gerenderd voor vier monsters. |
| Heatmap en volcano | Beide gerenderd. Heatmap 50 genen × 4 monsters. | Beide gerenderd. Heatmap 50 genen × 4 monsters. |
| `gene000` in de DE-tabel | Preview baseMean 48,03, log2FC +2,24, padj 0,05 | Preview baseMean 46,50, log2FC +2,22, padj 0,06 |
| Enrichment | Lege toestand voor clusterProfiler en decoupleR, beide nul rijen | Dezelfde lege toestand |
| Native export | Volcano-PDF van één pagina, 10.774 bytes. TSV met één `gene000`-rij. | Volcano-PDF van één pagina, 10.690 bytes. TSV met één `gene000`-rij. |

Beide exports zijn opgeslagen via de macOS-bewaardialoog. Elke TSV bevat de
kolommen van haar eigen `.diff_genes.DESeq2.txt`. Tekstvelden zijn exact gelijk.
Numerieke velden kwamen overeen binnen een relatieve tolerantie van `1e-13`.
De precieze waarden voor `gene000` zijn log2FC `2.24138269196067` en padj
`0.0471106551911872` bij Salmon, en log2FC `2.22322605685815` en padj
`0.0552903465564496` bij alignment.

Voor de alignment-TSV is padj verhoogd naar 0,10 en gezocht op `gene000`.
Voor de plotcontroles zijn padj 1 en minimum |log2FC| 0 gebruikt om beide
kleine fixtures volledig te tonen. De tijdelijke exports staan in
`/private/tmp/omnomnomics-explorer-beast.jwMZZU/exports`.

Na afloop kwamen de volledige bestandslijsten en SHA-256-snapshots van de
uitgepakte bronbomen overeen met de opname vóór het openen. Salmon had 64
bestanden en alignment 53. De app is normaal afgesloten en beide lokale
R-listeners weigerden daarna verbindingen.

## UI-bevinding

Met de standaardfilters bleef bij Salmon alleen `gene000` over. Dat gen staat
in de VST-matrix. De heatmap vereist minstens twee genen en meldt in dit geval
ten onrechte `No overlap`. Na het verruimen van de filters renderde de heatmap
meteen voor beide routes. De tekstbevinding staat los van de archiefcompatibiliteit.

De correctie is daarna in een aparte ad-hoc ondertekende macOS-testbuild met
dezelfde Salmon-map gecontroleerd. De standaardfilters leverden één gen en de
app vroeg om ruimere DE Table-filters. Met ruimere filters renderde de app weer
50 genen over vier monsters. De Shiny-regressietest dekt nul, één en meerdere
overeenkomende features.
