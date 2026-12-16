# macOS-distributiekandidaat, 10 december 2026

De Developer ID-build is beschikbaar. Zie [Ondertekend artefact](#ondertekend-artefact) voor de eerste ondertekende build en [Linux en macOS met PROGENy-weergave](#linux-en-macos-met-progeny-weergave) voor de latere kandidaten.

## Lokale artefacten

- App: `build/desktop-distribution/Omnomnomics DE Explorer.app`
- DMG: `build/desktop-distribution/Omnomnomics DE Explorer 0.1.0 arm64 local.dmg`
  (130.271.979 bytes). SHA-256
  `b90347eac9381050197d605afb9c5d052432e0307bf348f1a3c364cb75f40555`.
- De app heeft een ad-hoc-handtekening. Alle 78 bibliotheken, de R-executable
  en de buitenste app zijn individueel geverifieerd. De distributiescripts geven
  Developer ID-builds hardened runtime mee voor beide executables en gebruiken
  dezelfde signingidentiteit voor de hele bundel. De ad-hoc R-executable draait
  zonder hardened runtime omdat de lokale bibliotheken geen Team ID dragen.
- De minimumversie in de Mach-O-loadcommands en Info.plist is macOS 13.0 voor de
  app. De runtime is arm64 en heeft macOS 11.0 als bouwtarget. De uitgevoerde
  tests gelden voor arm64 op macOS 27.2.1 (26B131).

## Runtime en herkomst

De app bevat 55 R-packages en 79 Mach-O-bestanden voor R, opgebouwd uit 76
gepinde Conda-forge-archieven in `desktop/macos/runtime-osx-arm64.json`.
De lock registreert uitgever, naam, versie, build, bron-URL, SHA-256 en licentie.
Er zijn deze fase geen softwarepakketten toegevoegd aan of bijgewerkt in de
ontwikkelomgeving. R 4.4.1 laadt de bestaande Shiny 1.13.0, ggplot2 4.0.3 en
pheatmap 1.0.13. Deze drie packages zijn gebouwd onder R 4.4.3 en geven
daarom een versie-waarschuwing. De onderstaande functionele tests zijn met
die combinatie uitgevoerd.

`bundle_runtime.py` controleert de geïnstalleerde runtimebestanden tegen de
Conda-bestandsrecords, verifieert de SHA-256 van lokaal aanwezige archieven
en herschrijft de Mach-O-referenties naar bundelrelatieve paden. Van de
76 archieven konden 63 byte-voor-byte worden gecontroleerd. De dertien ontbrekende
cachearchieven staan in `Third Party Notices/cached-archive-check.json`. De
geïnstalleerde bronbestanden die de build eruit gebruikte zijn wel op SHA-256
vergeleken met hun Conda-records. De app heeft alleen het ingebouwde R in de
standalone build. Python, Conda en de HPC-pipeline zijn alleen eventueel op het
bouwsysteem aanwezig.

`Contents/Resources/Third Party Notices` bevat de licentieteksten,
bronverwijzingen, Conda-recepten en beschikbare feedstock-revisies.
Voor de GCC runtime-exception komt de licentietekst uit de lokaal geïnstalleerde
GCC 15.2.0. SHA-256 `9d6b43ce4d8de0c878bf16b54d8e7a10d9bd42b75178153e3af6a815bdc90f74`.
Voor FreeType 2.14.3 komt de tekst uit het lokale cachearchief van de
Conda-forge-metapackage voor diezelfde FreeType-versie. SHA-256
`5a5ee54c5001bbad1cdc1a57cc3dd4c42199b2da09d39c7ee41fab002d02967f`.
Voor openbare distributie moet de bijbehorende broncodelevering voor de relevante
GPL- en LGPL-componenten nog worden samengesteld en gecontroleerd aan de hand
van deze recepten en exacte archiveversies.

## Uitgevoerde controles

| Controle | Uitkomst |
| --- | --- |
| App uit een verplaatste bundel met spaties, bestaande RNA-resultaten | Alle zeven interactieve tabbladen geopend. Volcano-PDF 341.513 bytes, gefilterde TSV 6.246 rijen. Invoerbestanden byte-identiek voor en na. Twee waargenomen R-processen gestopt. |
| ATAC-pieken en ChIP-genlichamen | Synthetische fixtures. Twee opeenvolgende opens via projectmap en direct DE_calling, met tussendoor een onvolledig project dat een fout gaf. Beide exportformaten geslaagd. Twee gefilterde features per assay met effecten +2,75 en −3,5. Alle vier R-processen gestopt. |
| Gewone app, native interacties | Via Open Project een ATAC-fixture geopend. Direction Legend gaf B versus A. Gefilterde TSV via NSSavePanel opgeslagen en byte-voor-byte vergeleken met de geautomatiseerde export. Via Open Recent opnieuw geopend, hetzelfde contrast geladen en de app afgesloten. |
| Backendisolatie | App verplaatst en toegang tot Miniconda, Homebrew en /opt/R geweigerd. R startte met een opgeschoonde omgeving. Symlink naar resultaten werkte. Loopback was afgeschermd met een cookie. Na een geforceerde stop van de testouder verdween het R-proces en zijn sessiemap. |
| R-regressies | Discovery voor genes, peaks, gene_bodies en bins. Drie bestaande tests voor PCA, paletten en ORA/GSEA geslaagd. |
| DMG | hdiutil verify geslaagd. Read-only gekoppeld, Applications-link en geneste apphandtekening gecontroleerd. De drie R-namespaces laadden rechtstreeks vanuit het schijfimage. |
| Instruments Time Profiler | 40.000 synthetische features en 24 samples. Eerste batch volcano, PCA en heatmap 1,127 s, vier volgende batches 0,275–0,355 s. De opname staat in `build/desktop-bundled-verification/Explorer R Time Profiler.trace`. |
| Procesmetingen | RNA-workflow inclusief startup, tabbladen, exports, foutgeval en afsluiten 10,19 s. Gesamplede piek-RSS 106,4 MiB voor AppKit en 537,3 MiB voor R, exclusief WebKit. ATAC en ChIP samen 12,85 s met 106,3 MiB AppKit en 410,7 MiB R. Dit zijn metingen per scenario op deze Mac. |

De geautomatiseerde GUI-variant levert een pad aan dezelfde WKDownload-code.
De native bewaardialoog is afzonderlijk met de gewone build getest. De RNA-run
en profielopname gebruikten dezelfde gepinde runtime in de build voorafgaand aan
de toevoeging van het meegeleverde R-repositorybestand en de extra
licentieteksten. De gewone app, de backendisolatietest en de read-only DMG-test
gebruikten het artefact hierboven.

## Ondertekening en volgende controles

De inspectie in de macOS-inlogsessie vond nul bruikbare Developer ID
Application-identiteiten. Voor de volgende stap is die identiteit met de
bijbehorende private sleutel nodig in de lokale sleutelhanger. Voor
notarization gebruikt het script de naam van een bestaand lokaal
`notarytool`-profiel. Certificaten, sleutels en aanmeldgegevens horen buiten
het project.

Bouw een nieuwe kandidaat met dezelfde gepinde lokale prefix. De variabele
`EXPLORER_SIGN_IDENTITY` bevat de naam van de beschikbare Developer ID
Application-identiteit. De app en het schijfimage worden tijdens het bouwen
ondertekend.

```bash
export EXPLORER_R_PREFIX="$HOME/miniconda3/envs/omnomnomics-macos-test"
bash desktop/macos/build.sh build/desktop-signed
bash desktop/macos/package_dmg.sh \
  "build/desktop-signed/Omnomnomics DE Explorer.app" \
  "build/desktop-signed/Omnomnomics DE Explorer 0.1.0 arm64.dmg"
bash desktop/macos/notarize_dmg.sh "build/desktop-signed/Omnomnomics DE Explorer 0.1.0 arm64.dmg"
```

Stel `EXPLORER_SIGN_IDENTITY` in vóór het bouwen en `EXPLORER_NOTARY_PROFILE`
vóór de laatste opdracht. Het notarization-script geeft de DMG aan Apple,
stapelt het ticket, voert Gatekeeper-assessment uit en berekent de definitieve
checksum. Test vervolgens installatie vanaf een daadwerkelijk gedownloade en
in quarantaine geplaatste kopie op een schone Apple Silicon Mac of een schoon
account. Laat ook de geadverteerde minimumversie macOS 13 daar verifiëren.
Developer ID, notarization, deze Gatekeeper-route, de schone-machinecontrole
en publieke vrijgave staan open.

Apple-bronnen voor deze procedure.
[Distributieondertekening](https://developer.apple.com/documentation/xcode/creating-distribution-signed-code-for-the-mac).
[Bundelindeling](https://developer.apple.com/documentation/bundleresources/placing-content-in-a-bundle).
[Notarization](https://developer.apple.com/documentation/security/notarizing-macos-software-before-distribution).

## Gewijzigde bestanden

| Pad | Beginregel |
| --- | ---: |
| desktop/macos/Backend.swift | 27 |
| desktop/macos/main.swift | 137 |
| desktop/macos/launch.R | 35 |
| desktop/macos/build.sh | 1 |
| desktop/macos/bundle_runtime.py | 1 |
| desktop/macos/runtime_packages.R | 1 |
| desktop/macos/runtime-osx-arm64.json | 1 |
| desktop/macos/licenses/FreeType-2.14.3.txt | 1 |
| desktop/macos/licenses/GCC-Runtime-Library-Exception-3.1.txt | 1 |
| desktop/macos/sign.sh | 1 |
| desktop/macos/package_dmg.sh | 1 |
| desktop/macos/notarize_dmg.sh | 1 |
| desktop/macos/tests/Smoke.swift | 1 |
| desktop/macos/tests/run_gui.py | 1 |
| desktop/macos/tests/check_backend.py | 1 |
| desktop/macos/tests/check_dmg.sh | 1 |
| desktop/macos/tests/profile_runtime.R | 1 |
| src/omnomnomics/workflow/R/de_shared/io.R | 30 |
| docs/development/de-explorer-macos/DISTRIBUTION.md | 1 |

## Ondertekend artefact

De lokale Developer ID Application-identiteit was bruikbaar nadat het
geverifieerde publieke Developer ID G2-tussencertificaat van Apple was toegevoegd
aan de login-sleutelhanger met standaardvertrouwen. De eerdere controles zonder
geldige signingidentiteit beschrijven de situatie vóór die toevoeging.
[Apple PKI](https://www.apple.com/certificateauthority/).

- App: `build/desktop-signed/Omnomnomics DE Explorer.app`
- DMG: `build/desktop-signed/Omnomnomics DE Explorer 0.1.0 arm64.dmg`
- SHA-256 vóór stapling:
  `70ad0ca92d150efc36dd82672bf055bf032d3af46de04adfc000ee788ca3235d`.

Developer ID-validatie met `codesign` slaagde in de macOS-inlogsessie voor het
DMG en de app met haar geneste code. De app en ExplorerR dragen hardened
runtime en een beveiligde tijdstempel. Het DMG draagt eveneens een beveiligde
tijdstempel. De checksum kwam overeen en de gebundelde R-packages laadden
vanaf het alleen-lezen gekoppelde DMG. De codesign-validatie in de beperkte
shellsandbox gaf een fout. De verificatie buiten die sandbox en vanaf het
gekoppelde DMG slaagde.

Het lokale `notarytool`-profiel is nog nodig voor indiening bij Apple.
Notarization, stapling en de Gatekeeper-test op een schone Mac staan open.

## Kandidaat van 16 december 2026 vóór Volcano-correctie

De arm64-app met het heatmapicoon en de decoupleR-heatmap per sample is
ondertekend met Developer ID Application. De app en ExplorerR hebben
hardened runtime en een geverifieerde beveiligde tijdstempel. De ondertekende
DMG is alleen-lezen gekoppeld. De geneste handtekeningen zijn geverifieerd en
de meegeleverde R-runtime laadde Shiny, ggplot2 en pheatmap vanaf de gekoppelde
DMG.

- Ondertekende macOS-app (`build/desktop-signed-current/Omnomnomics DE Explorer.app`)
- Ondertekende macOS-DMG (`build/desktop-signed-current/Omnomnomics DE Explorer 0.1.0 arm64.dmg`)
- SHA-256 vóór stapling (`build/desktop-signed-current/Omnomnomics DE Explorer 0.1.0 arm64.dmg.sha256`)

Gatekeeper gaf bij de huidige app `Unnotarized Developer ID`. Voor een
eerste indiening staat de DMG klaar. Sla het notarisatieprofiel interactief
op in de sleutelhanger.

```bash
xcrun notarytool store-credentials omnomnomics-notary
```

De Windows-kandidaat (`build/desktop-portable-icons/win-64/Omnomnomics-DE-Explorer-win-64.zip`)
is een ongetekende ZIP met een `.cmd`-launcher. De SHA-256 (`build/desktop-portable-icons/win-64/Omnomnomics-DE-Explorer-win-64.zip.sha256`)
is geverifieerd. Een eerdere kandidaat startte via de launcher in de
Windows 11 x64-test-VM. Voor de huidige kandidaat staat de controle op een
gedownloade kopie onder SmartScreen nog open. Een publiek vertrouwde
Windows-handtekening vereist een afzonderlijke uitgever.
[Microsoft SmartScreen](https://learn.microsoft.com/en-us/windows/apps/package-and-deploy/smartscreen-reputation).

## Actuele kandidaat met Volcano-correctie

De Volcano-tab en de PDF-export gebruiken de volledige contrastresultaten.
Met de ondertekende arm64-runtime kregen de bestaande RNA-resultaten voor
Salmon en alignment elk 120 punten. De grafiek bleef gelijk toen de
DE-tabel via een zoekfilter nul rijen toonde. De aparte Volcano-drempels
bepalen de markering en referentielijnen. De grafiek vermeldt hoeveel
features een geldige log2 fold change en aangepaste P-waarde hebben.

- Ondertekende en genotariseerde macOS-DMG (`build/desktop-notarized-volcano/Omnomnomics DE Explorer 0.1.0 arm64.dmg`)
- SHA-256 na stapling (`build/desktop-notarized-volcano/Omnomnomics DE Explorer 0.1.0 arm64.dmg.sha256`)
- Windows x64 ZIP (`build/desktop-portable-volcano/win-64/Omnomnomics-DE-Explorer-win-64.zip`)
- Linux x64 tar.gz (`build/desktop-portable-volcano/linux-64/Omnomnomics-DE-Explorer-linux-64.tar.gz`)

Apple accepteerde de DMG met de Volcano-correctie. Het notarisatieticket is
aan de DMG gehecht en met `stapler validate` geverifieerd. Gatekeeper
accepteerde zowel de DMG als de app op de alleen-lezen gekoppelde DMG met
status `Notarized Developer ID`. De gebundelde R-packages laadden in een
opgeschoonde omgeving en de Volcano-bronbestanden kwamen overeen met de
geteste wijziging. De controle op een afzonderlijke schone Mac staat open.
Apple-notarisatielog (`build/desktop-notarized-volcano/notary-log.json`).

## Windows-kandidaat met PROGENy-weergave

De Windows x64 ZIP (`build/desktop-portable-progeny/win-64/Omnomnomics-DE-Explorer-win-64.zip`)
gebruikt de Volcano-correctie en toont de geselecteerde decoupleR-contrastscores
in volgorde van hun getekende waarde. Top N selecteert op absolute score.
De kleurenschaal gebruikt blauw voor negatieve scores, wit rond nul en rood
voor positieve scores. De weergave is vergeleken met een bestaand PROGENy-resultaat met 14 contrastscores. De app toont de geregistreerde richting
van het contrast in de zijbalk.

De ZIP is ongetekend. De Windows x64-test-VM controleerde de
SHA-256 (`build/desktop-portable-progeny/win-64/Omnomnomics-DE-Explorer-win-64.zip.sha256`)
van het over de lokale VM-brug ontvangen archief. De Start-menucontrole
bevestigde de launcher en het gebundelde pictogram. Bij de eerste twee
startpogingen in de geëmuleerde Windows 11 LTSC x64-gast verstreek de
wachttijd van 90 seconden. De twee backendlogs bleven leeg.
Het QEMU-log van deze testgast bevat ook schrijffouten door een volle
interne Mac-schijf. Na de verplaatsing is de bestaande VM opnieuw geopend
vanaf Data_SSD. Windows doorliep bij de koude start eerst systeemonderhoud.
Het nieuwe QEMU-log bevatte tijdens de observatie geen I/O-fouten. Windows
voltooide het systeemonderhoud en startte op Data_SSD als build
`10.0.26100.10251`. Na aanmelding bevestigde Windows CertUtil de
oorspronkelijke SHA-256 van dezelfde ZIP. Het Windows-volume had 27,3 GiB
vrij vóór het opnieuw uitpakken. De ongewijzigde launcher startte om
15:11:30 lokale gasttijd vanuit een verse extractie onder `Installed Explorer`.
De foutdialoog bevestigde opnieuw de time-out tijdens het opstarten van de
backend. `explorer-0oesyhe1.log` bleef leeg. De time-out is dus ook op de
externe SSD gereproduceerd. Er is nog geen oorzaak vastgesteld.

De diagnose gebruikte dezelfde extractie met een tijdelijke kopie van
het R-startscript met logregels en een backendwachttijd van 240 seconden.
De Python-launcher startte het R-proces na 0,8 seconden en meldde de
loopbackpoort na 95,9 seconden gereed. Dat valt buiten de standaardlimiet
van 90 seconden. In `explorer-bgn9x4kd.log` kostte het laden van de Shiny-app
en haar R-packages 81,0 seconden. De listener was 0,7 seconden later gereed.

In Edge laadde het synthetische project vier samples en het contrast
`B_vs_A`. Volcano renderde vijf geldige punten uit zes rijen, terwijl de
standaardfilters in de DE-tabel één rij doorlieten. Edge voltooide de
download van `B_vs_A.volcano.shiny.pdf` (4,9 KB) en opende de lokale PDF
met de grafiek. De PROGENy-grafiek toonde
TGFb (+7,35), MAPK (+7,08) en JAK-STAT (−3,85) in die volgorde, met rode
positieve balken en een blauwe negatieve balk. Na **Stop Explorer** waren
`Rscript.exe` en `Rterm.exe` afwezig en weigerde de loopbackpoort verbinding.
De standaardlauncher van deze ZIP heeft nog dezelfde wachttijd. Een test
op fysieke Windows x64-hardware staat open.

### Windows-download en uitgeverswaarschuwing

Op 16 december 2026 downloadde Edge in Windows 11 LTSC x64 onder UTM de
ZIP met langere opstarttijd en zichtbare opstartfeedback (`build/desktop-portable-startup/win-64/Omnomnomics-DE-Explorer-win-64.zip`)
via HTTP op het lokale netwerk. `certutil` bevestigde de
SHA-256 (`build/desktop-portable-startup/win-64/Omnomnomics-DE-Explorer-win-64.zip.sha256`).
De ZIP had `ZoneId=3`. **Extract All** in Verkenner gaf de uitgepakte
`.cmd` dezelfde herkomstmarkering. Het uitpakken van alle 18.989 items was
op het moment van de startproef nog bezig. De uitgepakte launcher kwam
byte voor byte overeen met die naast de eerder volledig geteste runtime.
Een kopie naast die runtime behield `ZoneId=3` en de verwijzing naar de
ZIP. Bij dubbelklikken toonde Windows **Open File – Security Warning**,
met **Unknown Publisher** en de opties **Run** en **Cancel**. Na eenmalig
**Run** toonde de launcher het starten van R en het laden van Shiny en
de R-packages. Edge opende na circa vijf minuten in de emulatie op
loopback. De synthetische `B_vs_A`-fixture toonde vier samples en vijf
geldige Volcano-punten uit zes features. De standaardfilters van de
DE-tabel lieten één rij door. Edge opende de nieuw geëxporteerde PDF
(4,9 KB, één pagina). Na **Stop Explorer** waren `pythonw.exe`,
`Rscript.exe` en `Rterm.exe` afwezig en weigerde de loopbackpoort
verbinding. De trage volledige Verkenner-extractie werd bij 4% gestopt.
De proef betrof een LAN-download. SmartScreen-reputatie voor een publieke
download-URL is nog niet getest.

Een aanvullende proef gebruikte `omnom-check.zip` (1.830 bytes) met de
ongewijzigde `.cmd` uit de distributie en vijf synthetische ATAC-bestanden
uit `desktop/macos/tests/run_gui.py`. Edge downloadde de ZIP en Windows
bevestigde SHA-256
`04a8eafec26ac1ab9eb5a9c8b0586c30995b43df4c2fb0152890addac8ae187a`.
**Extract All** pakte alle zes bestanden uit, ook de projectstructuur met
spaties. De `.cmd` behield `ZoneId=3`. Dubbelklikken in de uitgepakte map
toonde **Unknown Publisher**. De proef eindigde bij die melding. De kleine
ZIP bevatte geen runtime. Start, PDF-export en afsluiten zijn in de aparte
proef hierboven getest met de volledige runtime.

## Linux en macOS met PROGENy-weergave

De Linux x64 tar.gz (`build/desktop-portable-progeny/linux-64/Omnomnomics-DE-Explorer-linux-64.tar.gz`)
bevat dezelfde weergave. Bij het herpakken zijn alle 16.419 archiefitems
gecontroleerd. Alleen het R-bestand voor de enrichmentplots is vervangen.
Een gewone gebruiker in de Debian 12 x64-testgast controleerde de
SHA-256 (`build/desktop-portable-progeny/linux-64/Omnomnomics-DE-Explorer-linux-64.tar.gz.sha256`),
startte de launcher op loopback met het Salmon-testproject en controleerde
de afsluiting van R. De meegeleverde R-runtime renderde de PROGENy-grafiek
met positieve en negatieve scores en schreef een PDF.

Op 16 december 2026 opende dezelfde uitgepakte launcher, gestart als gewone
gebruiker in Openbox op Debian 12.15 x86-64, automatisch Chromium. Het
Salmon-testproject uit de Beast-pipelineproef toonde vier samples en het
contrast `treated_vs_control`. De Volcano-grafiek toonde 120 van 120 features
terwijl de DE-tabelfilters één rij doorlieten. Chromium downloadde een
geldige Volcano-PDF van één pagina (10.774 bytes). Na sluiten van het
laatste Explorer-tabblad stopten de launcher en R en luisterde de
loopbackpoort niet meer. De launcher is voor deze proef gestart vanuit
een tijdelijke gebruikersservice in de grafische sessie.

### Dubbelkliktest in Debian

Dezelfde Linux x64-distributie slaagde ook vanuit ROX-Filer in de
geëmuleerde Debian 12.15 x86-64-gast. Het archief had SHA-256
`9a0f37937ea120da57797f3a9a34c5383f4647283b22b01c243ae27ada12a63e`.
ROX-Filer stond standaard op enkelklikken, waardoor de eerste dubbelklik
twee sessies opende. Met de instelling voor dubbelklikken in het
afzonderlijke testprofiel startte één dubbelklik één R-backend op
`127.0.0.1:3715` en opende automatisch één tabblad in Chromium
156.0.8078.149. De testgebruiker had geen R, Rscript, Conda of Mamba op het
zoekpad.

- De Explorer vond `DE_calling` onder `ATAC Test Project` en toonde voor
  `ATAC_B_vs_A` vier synthetische monsters en vier features. De DE-tabel
  liet twee features door. De Volcano toonde de drie features met
  geldige plotwaarden.
- **Download Volcano PDF** leverde
  `ATAC_B_vs_A.volcano.shiny.pdf`, één pagina, 4.996 bytes, SHA-256
  `958473e427519badfe66885b23a154ac0dc9dd4acd17e7f36f46bc7428577f2a`.
  De backendlog meldde dat Fontconfig zijn standaardconfiguratie niet
  kon laden. De plot en PDF-export slaagden in deze sessie.
- Na **Stop Explorer** en het sluiten van het testtabblad waren de
  launcher en R weg en luisterde de loopbackpoort niet meer. De vijf
  projectbestanden behielden hun oorspronkelijke SHA-256-hashes.

Voor deze proef zijn drie pakketten uit het ondertekende Debian
Bookworm `main`-archief (`deb.debian.org/debian`) uitsluitend in de
testgast geïnstalleerd. De gedownloade en geïnstalleerde archieven zijn
gecontroleerd tegen de pakketindex.

| Pakket | Versie | Debian-beheerder | SHA-256 |
| --- | --- | --- | --- |
| `rox-filer` | `1:2.11-7` | Debian QA Group | `226ff80c17cc110a324e1610ae811b639cdac4e9fd9a4a04d1975415c86cfc2f` |
| `libgtk2.0-0:amd64` | `2.24.33-2+deb12u1` | Debian GNOME Maintainers | `d1e9a26a5961748f220c5989c89516fead2a5054b80914f94c71c3fee6fdebe3` |
| `libgtk2.0-common` | `2.24.33-2+deb12u1` | Debian GNOME Maintainers | `f55a9800d3721b1de246e4bfaf94a63ca50efdfa49eb5fa2362ed4fa79258299` |

### macOS met PROGENy-weergave

Alle negen tests voor de plotinstellingen slaagden met de gebundelde
macOS-runtime. De Enrichment-module renderde PROGENy-contrastscores en
synthetische CollecTRI- en DoRothEA-tabellen tegelijkertijd. Ook TF-scores
met een p-waarde groter dan 0,05 werden opgenomen in de grafiek. De
ondertekende Mac-app opende een bestaand RNA-project via de native kiezer.
Na afsluiten waren de R-processen en de loopbacklistener verdwenen.

De macOS arm64 DMG (`build/desktop-notarized-progeny/Omnomnomics DE Explorer 0.1.0 arm64.dmg`)
is ondertekend, door Apple geaccepteerd en voorzien van het ticket. Stapler
en Gatekeeper accepteerden de DMG. Gatekeeper accepteerde ook de app vanaf
de alleen-lezen gekoppelde DMG. De gebundelde R-packages laadden in een
opgeschoonde omgeving. Zowel de PROGENy-wijziging als de Volcano-correctie
zijn geverifieerd in de gesigneerde bundle.
SHA-256 na stapling (`build/desktop-notarized-progeny/Omnomnomics DE Explorer 0.1.0 arm64.dmg.sha256`) ·
Apple-notarisatielog (`build/desktop-notarized-progeny/notary-log.json`).

Op 16 december 2026 is dezelfde DMG via een tijdelijke LAN-download naar
een tweede fysieke Apple Silicon Mac (Mac Mini) overgedragen. De server
bevestigde de volledige overdracht van 131.693.906 bytes. Koen bevestigde
dat de afgesproken Safari-test vanuit een apart standaardaccount slaagde.
