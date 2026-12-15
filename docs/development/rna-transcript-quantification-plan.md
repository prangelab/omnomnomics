# Ontwerp voor bulk-RNA-kwantificatie met Salmon

**Ontwerpbesluit van 11 december 2026.** Omnomnomics krijgt een optionele route van bulk-RNA-FASTQ naar transcriptabundantie, genkwantificatie en de bestaande differentiële analyse. De gebruiker kiest `omnomnomics rna -M salmon`. Salmon krijgt een eigen stap-3-regel. Alle compatibele lanes van één biologisch monster gaan samen één quantjob in. Stap 11 aggregeert transcripten naar genen met tximport. Stap 12 gebruikt het volledige tximport-object in DESeq2.

**Status op 15 december 2026.** De eerste implementatie omvat CLI, referentiebouw, stap 3, 11 en 12, rapportage en een optionele Linux x86-64-lock. De synthetische acceptatie met de gelockte tools op Beast, de macOS Explorer-controle van beide resultaatarchieven en de vergelijking op zes echte RNA-bibliotheken zijn geslaagd. Lokale prestatiebenchmarking, native macOS-uitvoering en een tweede quantifier zijn vervolgwerk.

## 1. Doel en uitgangssituatie

Wie alleen genexpressie en DE nodig heeft, kan de kosten van genoommapping, BAM-merge, sortering, filtering en het opnieuw lezen of stagen van BAM's vermijden. De mogelijke winst betreft CPU-tijd, doorlooptijd en vooral tijdelijke opslag. De omvang daarvan is nog niet op Omnomnomics gemeten. In dit ontwerp betekent transcriptkwantificatie het schatten van fragmentabundanties. Er wordt geen constante pseudocount aan de gegevens toegevoegd.

De referentie voor bestaand pipelinegebruik is tag `0.6.1` op `61d47d6`. De onderzochte `main` staat op `c040770`. De lokale uitvoercontracten komen uit `codex/local-execution` op `2365aee`. Hercontroleer bij implementatie de relevante verschillen met de dan actuele checkout, inclusief het lopende Explorer-werk.

| Grens in de huidige code | Hergebruik en benodigde aanpassing |
|---|---|
| De CLI vertaalt publieke stappen naar interne regels. `auto/all` expandeert tot een aaneengesloten reeks. In het publieke RNA-overzicht staat 10 als hubgrens, terwijl de CLI de interne peakregel 10 voor RNA verwijdert. | Maak de keuze van doelen afhankelijk van assay én stap-3-methode, vóór expansie en invoercontrole. Eén resolutie voedt CLI, Snakefile, force en monitor. |
| Trim en FastQC verwerken afzonderlijke technische eenheden. De verpakte defaults zijn Skewer en HISAT2. De gewone RNA-invoer gebruikt een globale PE-detectie op basis van aanwezige R2-bestanden. | Hergebruik de trim- en QC-regels. Ontleen voor quant de geordende bestanden en layout aan een gecontroleerd monstermanifest. Kies bij een methodevergelijking expliciet dezelfde trimmer. |
| De huidige metadata leiden onder meer `filename_key`, `sample_id` en technische replicaten af. RNA stap 4 koppelt de BAM's aan het uiteindelijke monster. De ChIP-manifestcode bevat al FASTQ-inventarisatie en matevalidatie. | Deel de bepaling van technische eenheid naar biologisch monster. Houd assayspecifieke rollen, BAM-preparatie en controles in hun eigen route. |
| Stap 11 staget voor RNA de gefilterde BAM's en draait featureCounts op GTF-exons per `gene_id`, voor PE met `-p --countReadPairs`. Stap 12 verwacht één specifiek genoemd integer-countbestand. | Voeg een tweede invoertype voor gen-DE toe. Oudere projecten met een featureCounts-tabel behouden hun bestaande ingang bij stap 12. |
| De Snakefile kiest doelen, logt per stap, voert MultiQC uit en past retentie toe. Hergebruik steunt onder meer op `mtime`. Force en size guard kennen vaste regeluitvoer en BAM-stapgrenzen. | Maak outputs, hergebruik, cleanup en QC voor de nieuwe route expliciet. De gedeelde executor, Slurm-controller, logging en DE-resultatenschrijvers blijven inzetbaar. |

De relevante code staat in de [CLI en stapselectie](https://github.com/prangelab/omnomnomics/blob/main/src/omnomnomics/cli.py), [workflowconfig](https://github.com/prangelab/omnomnomics/blob/main/src/omnomnomics/workflow/config/workflow.yaml), [Snakefile](https://github.com/prangelab/omnomnomics/blob/main/src/omnomnomics/workflow/Snakefile.smk), [RNA-telling](https://github.com/prangelab/omnomnomics/blob/main/src/omnomnomics/workflow/rules/11.count_reads.smk), [RNA-DE](https://github.com/prangelab/omnomnomics/blob/main/src/omnomnomics/workflow/rules/12.call_DE.smk). De lokale ontwerpdoelen staan in `DESIGNGOALS.md`.

## 2. CLI, plan en publieke stapnummers

`-M` selecteert de methode van stap 3. Voor RNA worden de mogelijkheden `hisat2`, `star`, `star_te` en `salmon`. HISAT2 blijft de verpakte default. De eerste drie methoden leveren genoom-BAM's met de bestaande bestandscontracten. Salmon levert transcriptkwantificatie. ATAC en ChIP wijzen `-M salmon` af.

| Publieke stap | RNA met genoomaligner | RNA met Salmon |
|---|---|---|
| 1 | Trim per technische eenheid | Dezelfde trimstap, inclusief trimmetrics |
| 2 | FastQC per technische eenheid | Dezelfde FastQC-stap met HTML en ZIP |
| 3 | Eén genoommapping per technische eenheid | Eén transcriptkwantificatie per biologisch monster |
| 4 | Lane-BAM's of technische BAM's per monster samenvoegen, of één BAM doorgeven | Vervalt. Stap 3 heeft de lanes gezamenlijk verwerkt. |
| 5–7 | BAM-touch-up en filtering, indexering, pre/post-filter alignment-QC | Vereisen genoom-BAM's en zijn niet beschikbaar |
| 8–10 | BigWigs, gegroepeerde tracks en publieke hubgrens | Vereisen genoomsignaal en zijn niet beschikbaar |
| 11 | Genen tellen met featureCounts | Transcripten naar genen aggregeren met tximport |
| 12 | DESeq2 vanuit de integer-counttabel | DESeq2 vanuit het bewaarde tximport-object, met lengtecorrectie |

Voor `-M salmon` betekenen `-j auto` en `-j all` precies **1, 2, 3, 11, 12**. Stap 2 en 3 kunnen na de betreffende trimjobs parallel lopen. Ondersteun vroeg stoppen en laat instappen via de volgende grenzen.

| Selectie met `-M salmon` | Vereiste invoer | Eindproduct |
|---|---|---|
| `-j 1-3` | Raw FASTQ, monstermetadata en geschikte index | FastQC en complete samplequants |
| `-j 3` | Aangeleverde of herbruikbare trimmed FASTQ, metadata en index | Samplequants |
| `-j 11` | Complete samplequants met herleidbare referentie, samplelijst en compatibele tx2gene | Genmatrices en tximport-object |
| `-j 11-12` | Dezelfde invoer als stap 11 plus biologisch design | Genaggregatie en DE |
| `-j 12` | Bewaard stap-11-product, manifest, metadata en DE-configuratie | Nieuwe of hergebruikte DE-analyse, ook na cleanup van FASTQ, index of samplequants |

Behandel een expliciete ongeldige selectie als invoerfout, ook bij dry-run. Bijvoorbeeld bij `-M salmon -j 8`: “RNA-stap 8 maakt BigWigs en vereist een genoom-BAM. Geldige stappen met Salmon zijn 1, 2, 3, 11 en 12. Gebruik -j all voor de volledige Salmon-route.” Ook een expliciet bereik `1-12`, een BAM-duplicaatoptie of HOMER-tagdirectory-export vraagt om een gerichte melding. Voor een ontbrekend tussenproduct vermeldt de CLI het monster, het pad en de producerende stap. De geplande startgrens bepaalt welke eerdere producten vereist zijn.

## 3. Losse step file en lanecontract

**Voorgestelde step file:** `workflow/rules/3.quantify_salmon.smk`, naast de bestaande HISAT2- en STAR-regels. Deze regel krijgt de getrimde invoerlijsten van één monster en schrijft een compleet samplequantproduct. De planner kent per stap-3-methode het uitvoertype, het bereik van geldige stappen, de eenheid van werk en de bijbehorende doelen. Geef ook stap 11 een eigen transcriptimportregel. Het pad naar een BAM of een featureCounts-summary mag geen impliciete afhankelijkheid worden van een Salmon-doel.

De indeling in monsters is gedeelde logica, onafhankelijk van Salmon. Voor de alignmentroute gebruikt stap 4 deze indeling om BAM's te combineren. Voor transcriptkwantificatie gebruikt stap 3 haar als invoer. In een latere kallisto-step file kan dezelfde indeling naar de CLI-syntaxis van kallisto worden vertaald. De bestaande verpakte Snakemake-architectuur volstaat hiervoor.

1. **Ontdek de technische eenheden.** Lees `filename` en de bestaande `--sample-name`-selectoren. Bewaar het oorspronkelijke pad, de volledige lane- of technische stam, readnummer en de genormaliseerde sleutel afzonderlijk. Zo kan één metadataregel meerdere impliciete `_L00n`-lanes dekken zonder dat de lane-identiteit in het uitvoeringsplan verdwijnt. Test de ondersteunde FASTQ-extensies en naamvarianten, waaronder `_R1_001` en `_R2_001`. Een dubbelzinnige match of tweemaal toegewezen bestand geeft een fout.
2. **Groepeer naar de biologische eenheid.** Afzonderlijke technische stammen bij hetzelfde `sample_id` volgen de bestaande conventie van unieke, gevulde `technical_replicate`-waarden. Controleer overeenkomst van conditie, donor/blok, layout en bibliotheekprotocol. Biologische replicaten houden afzonderlijke ID's. Leg zowel de oorspronkelijke metadatarijen als één gevalideerde DE-rij per biologisch monster vast. Toets elk DE-design op de gereduceerde, geordende monstertabel.
3. **Vorm de invoerlijsten.** Sorteer PE-invoer als paren op technische eenheid, controleer voor ieder paar R1 en R2 en projecteer daarna naar twee even lange lijsten in dezelfde volgorde. SE gebruikt één lijst. Een geïsoleerde R1 is alleen geldig met een expliciete SE-verklaring. Ontbrekende of dubbele mates, gemengde layout binnen één monster en tegenstrijdige strandedness stoppen de planning. Lever aanvankelijk homogene SE- en PE-projecten. Gemengde projecten vergen ook gevalideerde per-eenheidkeuzes bij trimmen en FastQC.
4. **Kwantificeer gezamenlijk.** Geef alle compatibele lanes in één Salmon-aanroep door. De invoerbestanden kunnen afzonderlijk blijven. Salmon schat daarmee één fragmentverdeling en één set transcriptabundanties voor het monster. Het sommeren van afzonderlijke lanequants reconstrueert die gezamenlijke schatting in het algemeen niet, onder meer door de verdeling van ambigu toegewezen fragmenten. Stap 11 heeft uitsluitend transcript-naar-genaggregatie als taak.
5. **Rapporteer op de juiste schaal.** Dry-run en monitor tonen in stap 1–2 technische eenheden, in stap 3 biologische monsters en in stap 11 één cohortimport. Bewaar de exacte lanes en matevolgorde per quantjob. FastQC blijft per lane beschikbaar. Het Salmon-toewijzingspercentage heeft betrekking op de gezamenlijke quantjob.

De bestaande muis-forebraintutorial vormt een concrete acceptatietest. Acht single-end FASTQ's omvatten twee technische eenheden per biologisch monster, twee biologische replicaten bij E10.5 en twee bij E12.5. Het verwachte plan is acht trimjobs, acht FastQC-eenheden, **vier Salmon-jobs**, één genimport met vier monsterkolommen en een contrast E12.5 versus E10.5. Voeg een aparte PE-fixture met echte laneparen toe. Tutorialmetadata (`MANUSCRIPT/STAR_PROTOCOLS/CONFIG/rna.metadata.tsv`) · Bronbestanden en checksums (`MANUSCRIPT/STAR_PROTOCOLS/tutorial_fastq_manifest.tsv`) · [Metadata-implementatie](https://github.com/prangelab/omnomnomics/blob/main/src/omnomnomics/metadata.py) · [Bestaande BAM-merge](https://github.com/prangelab/omnomnomics/blob/main/src/omnomnomics/workflow/rules/4.merge_lanes_and_clean_names.smk)

**Bibliotheektype.** Ondersteun automatische detectie en expliciete geldige Salmon-types, waaronder SE `U/SF/SR` en gebruikelijke inward PE `IU/ISF/ISR`. Controleer de combinatie met de gevonden layout. Registreer aangevraagd type, gedetecteerd type, compatibiliteitsmetrics en waarschuwingen. Meld onbesliste detectie met de mogelijkheid het protocol op te geven. Leg voor SE de gebruikte fragmentlengteverdeling (gemiddelde, SD en herkomst) vast, voor PE de waargenomen verdeling. Neem mappingmodus en biasinstellingen expliciet in het runmanifest op. [Salmon-CLI](https://combine-lab.github.io/salmon/reference/cli/)

## 4. Referentie, tx2gene en index

Het bestaande model `<genome_assembly_dir>/<assembly>/` ondersteunt `omnomnomics genomes quant-index` om een geïnstalleerde assembly aan te vullen. Bij een nieuwe assembly kan Salmon ook worden aangevraagd met `genomes install --indexers`, bijvoorbeeld `--indexers hisat2 salmon`. Beide gebruiken dezelfde referentiebouwer en opslagindeling. Resolutie volgt de bestaande workflow-, site- en runconfiguratie. Een overzicht van aanwezige en geverifieerde quantreferenties bij `genomes installed` is een afzonderlijke uitbreiding. [Genoomgids](../guides/genomes.md) · [Genomehelper](https://github.com/prangelab/omnomnomics/blob/main/src/omnomnomics/genomes.py)

| Bestand of directory onder de assembly | Inhoud |
|---|---|
| `fasta/genome.fa`, `annotation/genes.gtf` | Bronnen van de bestaande assembly met precieze provider, assembly, annotatierelease en hashes |
| `transcriptomes/<ref-id>/` | Gesplicete transcript-FASTA, `tx2gene.tsv`, selectie en normalisatie van IDs, targetlijst, registraties van uitzonderingen en bronmanifest |
| `transcriptomes/<ref-id>/indexes/salmon/<index-id>/` | Complete versiegebonden index, bouwparameters, decoymanifest, inventaris van bestanden en SHA-256's |

- **Bronnen.** Leid in het voorkeursprofiel de transcriptsequenties af uit de exons van exact de gebruikte GTF op exact de gebruikte genoom-FASTA. Controleer contignamen, intervallen, exonvolgorde, strand en reverse complement. Ondersteun ook een aangeleverde compatibele provider-FASTA met aantoonbaar dezelfde release en targetselectie. Documenteer onder meer cDNA/ncRNA-dekking. Een gedeelde assemblybenaming bewijst geen annotatiecompatibiliteit.
- **IDs.** Verbind transcript-ID aan stabiel gen-ID. Gen-symbolen zijn annotatie. Behoud originele IDs, inclusief versies. Pas een providerconversie alleen controleerbaar en botsingsvrij toe, bijvoorbeeld met een expliciet GTF-attribuut voor de transcriptversie. Herhaalde identieke relaties uit exonregels mogen samenvallen. Stop op ontbrekende of dubbelzinnige genmapping van een te kwantificeren target, dubbele FASTA-ID of botsing na normalisatie. Rapporteer geannoteerde maar uitgesloten targets. Vergelijk bij import de effectieve index-/quanttargetset met het manifest.
- **Decoys.** Valideer eerst selectieve alignering met de volledige genomische referentie als decoy. Leg de namen vast en voorkom ID-botsingen tussen transcripten en decoys. Indexeer decoys volgens het Salmon-formaat en sluit ze uit van de genmapping. Rapporteer identieke transcriptsequenties, vooral over gengrenzen, en expliciet hoe de indexbouwer duplicaten en uitgesloten sequenties behandelt. Een lichtere index krijgt een eigen profiel en identiteit.
- **Hergebruik.** Onderscheid de identiteit van de sequenties/index van die van de transcript-genrelaties. Een gecorrigeerde genmapping bij identieke indextargets vraagt herimport, geen nieuwe quantificatie. Sleutels omvatten de relevante bronchecksums, selectie, ID-beleid, decoyset, indexformaat, Salmon-build en parameters. Noteer de exacte bouwopdracht en hashes van de uiteindelijke indexbestanden. Bouw pas na expliciete referentievoorbereiding, onder lock en in een tijdelijke directory op hetzelfde filesystem. Publiceer na verificatie met een atomaire rename. Concurrerende bouwers kunnen de voltooide generatie hergebruiken.
- **Distributie.** De gedeelde index mag op een ruimere machine worden gebouwd. Verifieer na overdracht de inventaris en compatibiliteit met de lokale toolbuild. Indexbouw heeft een eigen resource- en schijfbudget. Een DE-only herstart heeft de index niet meer nodig.

Primaire documentatie: [Salmon-index en decoys](https://combine-lab.github.io/salmon/reference/cli/), [invloed van de mappingmethode op kwantificatie](https://doi.org/10.1186/s13059-020-02151-8).

## 5. Transcriptoutput, statistiek en Explorer

De eerste versie ondersteunt gen-DE voor conventioneel gefragmenteerd bulk-RNA. Variabele isoformverhoudingen kunnen de gemiddelde effectieve lengte van een gen per monster veranderen. Bij gelijkblijvende molecuulaantallen kan dan het aantal fragmenten voor dat gen verschuiven. De gekozen DE-route verwerkt die lengte-informatie.

| Strategie | Gebruik | Besluit |
|---|---|---|
| `tximport(type="salmon", tx2gene=..., countsFromAbundance="no")` met `DESeqDataSetFromTximport` | Geef de complete tximport-lijst aan de DESeq2-constructor. De geschatte gencounts en de abundantiegewogen, monsterafhankelijke effectieve genlengtes leveren samen de basis voor normalisatie. DESeq2 verzorgt de benodigde countafronding en normalisatiefactoren. | **Standaard.** Dit volgt het uitgewerkte Salmon-voorbeeld van de DESeq2-auteurs. |
| `lengthScaledTPM` of `scaledTPM` | tximport berekent voor bibliotheekomvang geschaalde counts uit abundantie. Bij deze invoer hoort geen extra lengte-offset. | Ook gedocumenteerde geldige strategieën. Geen extra gebruikerskeuze in v1. |
| Bestaande featureCounts-tabel | Integer gen-countmatrix via `DESeqDataSetFromMatrix` | Bestaande route en contract voor oudere count-only projecten. |

TPM is geschikt voor rapportage. Geschatte gencounts zonder hun lengte-informatie zijn onvoldoende als enige DE-invoer voor de gekozen Salmon-strategie. Voor 3′-tagbibliotheken kan lengtecorrectie juist bias veroorzaken. Zulke protocollen vragen een afzonderlijke modelkeuze. [tximport-vignette](https://bioconductor.org/packages/release/bioc/vignettes/tximport/inst/doc/tximport.html#downstream-dge-in-bioconductor) · [DESeq2-vignette](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html#transcript-abundance-files-and-tximport-tximeta)

**Stap 3.** Bewaar per monster onder `RNA_quant/salmon/<sample_id>/` minimaal `quant.sf` met transcript-ID, lengte, effectieve lengte, TPM en geschatte fragmentcounts, plus `aux_info/meta_info.json`, `lib_format_counts.json`, `cmd_info.json` en het geverifieerde samplemanifest. Bewaar de native relatieve submappen voor MultiQC. Versie één levert transcriptabundantie en hypothesetoetsing op genniveau. [Salmon-outputformaat](https://combine-lab.github.io/salmon/reference/output-formats/)

**Stap 11.** Schrijf onder `DE_calling/quantification/` het volledige gengeaggregeerde `txi`-object als RDS, leesbare matrices voor geschatte fragmentcounts, gen-TPM en gemiddelde effectieve genlengte, en een importmanifest. Registreer daarin samplevolgorde, methode, packageversie, `countsFromAbundance`, targetdekking, genen met nul expressie, bronquantchecksums en gebruikte tx2gene. Controleer dat dimensies, IDs en kolomvolgorde overeenkomen en valideer de getallen volgens de tximport-uitvoer. De menselijke export behoudt de oorspronkelijke precisie. Gebruik een eigen bestandsnaam die duidelijk maakt dat het om geschatte fragmentcounts gaat.

**Stap 12.** Herken de twee invoertypen expliciet. Voor Salmon leest de gerenderde analyse de geverifieerde RDS en ordent de biologische metadata exact naar de kolommen van `txi$counts`. Bouw het DESeq2-object met `DESeqDataSetFromTximport` en filter daarna het object op genen, zodat de counts en effectieve lengtes dezelfde rijen behouden. Deel vervolgens de bestaande fit, design, contrasten, shrinkage, VST, plots en enrichment. Controleer ook het optionele SVA-pad met zijn expliciete matrixinvoer en behoud de lengte-informatie in de uiteindelijke fit. Valideer de referentieniveaus, modelrang en residuele vrijheidsgraden per gevraagde analyse.

**QC en export.** De huidige template veronderstelt onder meer één `sizeFactor` per monster en zoekt naar een featureCounts-summary. Maak beide methodebewust. Registreer het gebruikte normalisatietype en gebruik DESeq2 voor de genormaliseerde counts. Rapporteer bij Salmon verwerkte en toegewezen fragmenten, beschikbare decoy- en library-type-statistieken en hun noemers. Houd ruwe reads, PE-fragmenten en geschatte counts uit elkaar. Een DE-only project moet de compacte QC en provenance kunnen lezen nadat de oorspronkelijke quantdirectories zijn opgeruimd.

**Explorer.** Behoud de contracten voor `metadata_derived.tsv`, `qc/vst_matrix.tsv`, `qc/normalized_counts.tsv`, `contrast_plan.tsv`, `*.diff_genes.DESeq2.txt` en de bestaande enrichment- en plotstructuur. Houd IDs, richting en coëfficiënten intact. Neem gerenderde scripts, gebruikte biologische metadata, DE-config, importmanifest en RDS op in de reproduceerbare export. Test het openen van de resultaten en het uitvoeren van het gerenderde model na verplaatsing. Alleen de analyseomgeving hoeft tximport-producten te kunnen verwerken. De bestaande viewer leest voltooide tabellen. Test bij meervoudige DE-configuraties de koppeling van QC en resultaten aan de juiste analyse. [RNA-template](https://github.com/prangelab/omnomnomics/blob/main/src/omnomnomics/workflow/templates/de_core.R.tmpl) · [Explorer-discovery](https://github.com/prangelab/omnomnomics/blob/main/src/omnomnomics/workflow/R/de_shared/io.R)

## 6. Herstart, opslag en uitvoering

**Identiteit en hergebruik.** Gebruik inhoudelijk stabiele specificaties als DAG-input, passend bij de huidige mtime-herstartlogica. Leg per monster invoeridentiteit, geordende lanes, trimconfiguratie, index, toolbuild, librarytype en biasparameters vast. Gebruik bronchecksums of een gecontroleerd checksummanifest. Een rundatum alleen mag een resultaat niet ongeldig maken. Schrijf quant- en importoutputs tijdelijk, verifieer de complete set en publiceer deze als één generatie. Een gedeeltelijk resultaat is bij herstart herkenbaar als onvoltooid.

| Verandering | Eerste grens die opnieuw moet worden uitgevoerd |
|---|---|
| Eén lane of de triminstelling van één monster verandert | De betreffende invoer/trim en quantjob, dan cohortimport en DE |
| Indextargets, decoyprofiel of quantinstellingen veranderen | De betrokken quantjobs, daarna import en DE |
| Alleen de transcript-genrelatie verandert | Stap 11, daarna stap 12 |
| Alleen design of contrast verandert | Stap 12 vanuit het bewaarde tximport-object |
| Zelfde invoer en instellingen, nieuwe run | Hergebruik van complete geldige producten |

Hanteer in v1 één quantificatiemethode per experimentdirectory. Detecteer ook bestaande featureCounts-projecten zonder routemanifest. Een vergelijking gebruikt twee projectmappen met dezelfde beschermde FASTQ-bronnen. Een afwijkende `--de-out-dir` biedt onvoldoende scheiding omdat metadata, QC, scripts en ZIP gedeelde namen hebben. Forceer uitsluitend de regels en producten van de gevraagde route. Verifieer geldigheid en bronbescherming vóór eventuele cleanup.

**Retentie en rapportage.** `all` bewaart de volledige uitvoer. `pruned` bewaart samplequants en genproduct voor goedkope herimport en DE. `minimal` bewaart de aangeleverde bronnen, de gevraagde terminale producten en hun herstart- en provenancegegevens. Een run die bij stap 3 eindigt houdt zijn samplequants. Bij een volledige DE-run blijft het model reproduceerbaar met de stap-11-bundel. Ruim eigen trimmed FASTQ pas op zodra alle gevraagde FastQC- en quantconsumenten van die invoer gereed zijn. Aangeleverde trimmed reads of quants bij late instap hebben bronbescherming. De size guard mag vereiste DE-invoer nooit opruimen om de cap te halen. Log de omvang, beslissing en eventueel resterende overschrijding. [Opslagbeleid](../operations/storage.md) · [Bronbescherming](https://github.com/prangelab/omnomnomics/blob/main/src/omnomnomics/storage.py)

Cache lichte trim- en quantmetrics vóór cleanup. Laat MultiQC de gerichte bestanden van de huidige run gebruiken, ook bij hervatting, en respecteer `--no-multiqc`. Toon per-lane FastQC en sample-level Salmon-QC. Controleer de werkelijke parser met de gelockte MultiQC 1.35. Plaats ontbrekende BAM-metrics buiten het Salmon-rapport. Neem het effectieve plan, de hergebruikte producten en de werkelijke status per stap op in runlog en monitor. [MultiQC Salmon-module](https://docs.seqera.io/multiqc/modules/salmon) · [Monitoring](../operations/monitoring.md)

**Linux lokaal.** Gebruik de bestaande foreground-executor met CPU-affiniteit, totaal RAM-budget en maximaal gelijktijdige jobs. Reserveer voor de controller `max(512 MiB, ⅛ van het totale RAM-budget)`. Geef quantificatie per monster, cohortimport en DE elk een eigen resourceprofiel. Schat het geheugen voor quantificatie uit index en threads. Schaal de importschatting met het aantal transcripten en monsters. Twee gelijktijdige jobs moeten binnen het totale budget passen. Gebruik een expliciet threadbudget en een eigen `--radScratchDir` onder de beheerde `$TMPDIR`: Salmon 2.12 schrijft een tijdelijk RAD-bestand bij iedere quantificatie. Controleer ruimte op project- én scratchvolume. De dry-run toont jobs, hergebruik, index, gereserveerd RAM, threads en scratchlocatie. De runlog rapporteert actieve handhaving. `strict` vereist een geverifieerde harde cgroup-limiet vóór analyse; `auto` kan de bestaande watchdog gebruiken. Ctrl-C en een geheugenstop moeten bruikbare voltooide resultaten overlaten. [Lokale uitvoering](../operations/local.md) · [Salmon 2.12-releasenotities](https://github.com/COMBINE-lab/salmon/releases/tag/v2.12.0)

**Slurm.** De CLI dient de controller in en keert na indiening terug. Laat de controller de quantjob per monster en de aggregatiejob plannen met eigen resourceprofielen binnen de bestaande partition-, walltime-, constraint- en pacinginstellingen. Houd account- en sitespecifieke waarden in de siteconfig. Op Snellius gebeurt substantiële indexbouw via `sbatch`. De projectdata staan op shared scratch en jobtijdelijke bestanden onder `$TMPDIR`. Gebruik `scratch-node` als fysieke node-local scratch nodig is en kopieer vereiste uitvoer terug vóór jobeinde. Respecteer de minimale Rome-slice en controleer de werkelijke Slurm-toewijzing. Geef een kommagescheiden stapselectie via de submitomgeving door en verifieer na selectieve indiening het publieke plan en de DAG. [Slurm-uitvoering](../operations/slurm.md) · [Verpakt profiel](https://github.com/prangelab/omnomnomics/blob/main/src/omnomnomics/workflow/slurm_profile/config.yaml)

## 7. Methodekeuze, afhankelijkheden en distributie

| Eigenschap | Salmon | kallisto |
|---|---|---|
| Methode en robuustheid | Selectieve alignering scoort kandidaatplaatsingen. Genomische decoys vangen een deel van de reads op dat anders aan transcripttargets zou worden toegewezen. | Pseudoalignering bepaalt verenigbare transcripten. Een D-list kan storende k-mers maskeren. De werking verschilt van scorende decoy-alignering. |
| CPU, RAM en opslag | Geen genoom-BAM nodig. De volledige decoy-index, indexbouw en tijdelijk RAD dragen bij aan de piek. Hergebruik en distributie van de index kunnen doorslaggevend zijn. | Een transcriptome-only index en directe pseudoalignering zijn aantrekkelijk voor kleine machines. Indexprofiel, parallelle jobs en eventuele bootstraps bepalen mede de werkelijke kosten. |
| Bibliotheken en uitvoer | SE en PE, expliciete of automatische library-typekeuze, `quant.sf` en diagnostiek voor tximport/MultiQC. | SE vereist gemiddelde fragmentlengte en SD. PE accepteert laneparen. Bulk-`quant` kan abundance-TSV en `run_info.json` leveren. Controleer de lezer bij plaintext of HDF5. |
| Platform en beheer | Linux x86-64- en macOS-arm64-builds. De Salmon 2-index verschilt van de 1.x-index. | Linux x86-64- en macOS-arm64-builds. De Bioconda-build brengt onder meer HDF5 mee. Bulk-quantificatie vereist geen single-cell toolchain. |

Salmon is de eerste keuze vanwege de selectieve alignering, decoyondersteuning en bibliotheekdiagnostiek. Een productiebackend voor kallisto wordt zinvol als een gemeten RAM- of opslagvoordeel een relevante groep machines ontsluit, of voor reproduceerbare voortzetting van bestaande kallisto-cohorten. Later volstaan daarvoor een losse stap-3-regel, indexprofiel, QC-parser en tximport-invoeradapter. Historische toolbenchmarks voorspellen geen concrete Omnomnomics-doorlooptijd. [kallisto-handleiding](https://pachterlab.github.io/kallisto/manual) · [Bray et al.](https://doi.org/10.1038/nbt.3519) · [Salmon-mappingmodi](https://combine-lab.github.io/salmon/guides/mapping-modes/)

**Omgeving.** Voeg een apart, optioneel en gelockt Linux x86-64-component `rna-quant` toe voor Salmon en tximport. Stap 3 en de R-import van stap 11 gebruiken de overeenkomstige executables via een vastgelegd prefix. Stap 12 gebruikt DESeq2 uit de hoofdomgeving. De huidige hoofdlock bevat R 4.5.2, DESeq2 1.50.2 en MultiQC 1.35. Controleer versiecompatibiliteit, vooral de overdracht van de RDS tussen de omgevingen. Registreer beide inventarissen. [Lockbeleid](https://github.com/prangelab/omnomnomics/blob/main/locks/README.md) · [Installatie- en verificatiescript](https://github.com/prangelab/omnomnomics/blob/main/scripts/create_locked_environment.sh)

De volgende kandidaatbuilds zijn bij het ontwerp op naam, versie en registermetadata gecontroleerd. De hashes zijn registerwaarden voor de archieven. Download-, installatie- en runtimeverificatie behoren tot de latere implementatiefase.

| Gebruik | Upstream en publicerende partij | Archive in het Bioconda-kanaal | SHA-256 |
|---|---|---|---|
| Quantificatie | COMBINE-lab, verpakt door Bioconda | `linux-64/salmon-2.12.0-hfa8f182_0.conda` | `7f968927e59b5d52508f20b57f261a5d8a63dda30b34e413a5b4d26005b6bbc4` |
| Genimport | Michael Love, Charlotte Soneson en Mark Robinson, Bioconductor, verpakt door Bioconda | `noarch/bioconductor-tximport-1.38.2-r45hdfd78af_0.conda` | `7672dbd4f86238e4cc209919452cb88fb05b11746f51de867a62f2408379e3ce` |
| Latere vergelijking | Pachter Lab, verpakt door Bioconda | `linux-64/kallisto-0.52.0-hd638d68_1.conda` | `7d09d3fe2f687c96b8f452d61b6b62453ad0d16bd83321a35245976ccc38f59c` |

Leg vóór een installatie de overeengekomen dependencies vast in het projectmanifest. Controleer registry-, kanaal- en proxyoverrides, de volledige gelockte afhankelijkheden, buildidentiteiten en checksums. Gebruik de bestaande releaseprocedure en een verse, geïsoleerde testomgeving voor de eerste uitvoering. Lever wheel/sdist met de nieuwe step file en importassets. Test vanuit een geïnstalleerd pakket buiten de checkout. De benchmarkkandidaat kallisto hoort pas bij de latere vergelijking. [Salmon-registerrecord](https://api.anaconda.org/release/bioconda/salmon/2.12.0) · [tximport-registerrecord](https://api.anaconda.org/release/bioconda/bioconductor-tximport/1.38.2) · [kallisto-registerrecord](https://api.anaconda.org/release/bioconda/kallisto/0.52.0)

## 8. Implementatievolgorde en functionele acceptatie

| Fase | Leverbaar resultaat | Controle vóór afronding |
|---|---|---|
| 1. Planner en referentie | `-M salmon`, methodespecifiek plan, monsterindeling, indexhelper, referentie- en indexmanifest | Test `auto/all`, expliciete geldige en ongeldige stappen, bestaande RNA/ATAC/ChIP-plannen en oude count-only instap. Test transcriptsequenties op beide strengen, ID-versies, naamconflicten, verkeerde release, beschadigde index en gelijktijdige bouw. |
| 2. FASTQ naar transcript | Linux-helperomgeving, losse Salmon-regel, readlijsten per monster, atomair quantproduct en methode-QC | Synthetische SE- en PE-fixtures met meerdere lanes, replicaten, multi-exongenen, homologe regio en decoy. Controleer ontbrekende mate en tegenstrijdig protocol. Vergelijk dezelfde geordende reads als lane-invoer en als één stroom. Draai de viermonster-tutorial als gerichte integratieproef of gebruik de vastgelegde subset. |
| 3. Transcript naar gen-DE | tximport-bundel, twee getypeerde DE-ingangen, overdraagbare export en Explorer-resultaten | Vergelijk counts, `avgTxLength`, normalisatiefactoren, geteste genen en DE-uitkomsten met een onafhankelijke directe tximport/DESeq2-analyse op dezelfde input, filtering en design. Toets contrasttekens en numerieke toleranties. Gebruik voldoende genen en replicaten voor een echte fit, met een werkelijk DE-gen en een gen met constante moleculeabundantie en verschuivend isoform. Beoordeel dat laatste op effectbias over een gecontroleerde simulatie. Test tevens SVA wanneer geactiveerd, kleine-matrix-VST, herhaalde DE-configs en een verplaatste export. |
| 4. Uitvoering en herstel | Linux- en Slurm-resources, routebewuste monitor, cleanup en MultiQC | Test echte late instap bij 3, 11 en 12, hergebruik zonder overbodige workers, geforceerde DE, gewijzigde lane, gewijzigde genmapping, Ctrl-C, te weinig RAM/scratch en bronbescherming bij alle retentiepolicies. Test een Slurm-dry-run en een kleine controller/worker-uitvoering. |
| 5. Handoff | Gepinde testcommit, verifieerbare installatie, kleine fixtures, exacte commando's en compact acceptatierapport | Koen voert de Beast-eindtest uit. De validatiechat krijgt code- en lockidentiteiten, DAG, checksums, resourcehandhaving, testuitslagen en open afwijkingen. Gebruik een afzonderlijk validatieproject naast bestaande bevroren runs. |

**Vergelijking met de beproefde alignmentroute.** Gebruik op dezelfde fixture dezelfde FASTQ's, trimmer, annotatie, metadata, filters en contrasten. Controleer dat beide routes dezelfde vier biologische monsters en contrastrichting opleveren en biologisch verklaarbare verschillen rapporteren. Verwacht verschillen bij ambigue reads, isoformwissels en de huidige ongestrande featureCounts-aanroep. Gebruik voor harde numerieke juistheid de directe referentie van dezelfde methode. Gebruik de alignmentroute als vergelijking op projectniveau.

## 9. Gedeelde acceptatie op Beast en in DE Explorer

Koen voert de native Linux-test uit. De Salmon-testbranch bevat de gevalideerde
lokale executor van `main` op `e2b6f374baa8a317bb843ab9a0bf9a6233e5c279`.
De eerdere RNA-, ATAC- en ChIP-runs blijven bewijs voor die executor. Voor
Salmon volstaan twee verse projecten met dezelfde kleine paired-end fixture.
De run genereert meteen de twee resultaatbestanden voor de Mac-acceptatie.
[Beast-validatie van de lokale executor](local-execution/BEAST_VALIDATION.md)

### Installatie en workflow op Beast

Voer dit Bash-blok uit vanuit de root van een aparte checkout op de
meegeleverde Salmon-testcommit. Gebruik een werkvolume met ruimte voor de
installatie en fixture. De nieuwe prefixen houden de eerder gevalideerde
installatie beschikbaar. De hoofdlock en optionele lock gebruiken dezelfde
R 4.5.2-basis. Het installatiehulpscript gebruikt Python 3 uit de
hoofdomgeving om de optionele pakketrecords te controleren.

```bash
set -euo pipefail

MAIN_BASE=e2b6f374baa8a317bb843ab9a0bf9a6233e5c279
git merge-base --is-ancestor "$MAIN_BASE" HEAD
git log -1 --format='Salmon testcommit %H'
MICROMAMBA_EXE="$(command -v micromamba)"
export MICROMAMBA_EXE

TESTROOT="$(mktemp -d "$PWD/rna-quant-acceptance.XXXXXXXX")"
printf 'Testmap: %s\n' "$TESTROOT"

bash scripts/create_locked_environment.sh main "$TESTROOT/env-main"
"$MICROMAMBA_EXE" run -p "$TESTROOT/env-main" \
  bash scripts/create_locked_environment.sh rna-quant "$TESTROOT/env-quant"
"$MICROMAMBA_EXE" run -p "$TESTROOT/env-main" \
  python -m pip install --no-deps --no-build-isolation --no-index .

run_omnom() {
  "$MICROMAMBA_EXE" run -p "$TESTROOT/env-main" omnomnomics "$@"
}

FIX="$TESTROOT/test"
"$MICROMAMBA_EXE" run -p "$TESTROOT/env-main" \
  python scripts/validation/rna_quant_fixture.py prepare \
  --root "$FIX" --quant-prefix "$TESTROOT/env-quant" --seed 1337 --layout PE

run_omnom genomes quant-index --site-config "$FIX/site.yaml" \
  --assembly toyRNA --quantifier salmon --transcripts "$FIX/transcripts.fa" \
  --annotation-release toyRNA-fixture-v1 --decoys genome --threads 4

common=(--site-config "$FIX/site.yaml" -g toyRNA -m "$FIX/metadata.tsv"
        --sample-name sample --de-columns condition --de-config "$FIX/de.yaml"
        -T fastp --execution local --local-cores 4 --local-memory 16GiB
        --local-max-parallel-jobs 1 --local-limits auto)

run_omnom rna -i "$FIX/salmon" "${common[@]}" \
  -M salmon -j auto --dry-run 2>&1 | tee "$TESTROOT/salmon-plan.log"
run_omnom rna -i "$FIX/salmon" "${common[@]}" \
  -M salmon -j auto --retention-policy pruned 2>&1 | tee "$TESTROOT/salmon-run.log"
run_omnom rna -i "$FIX/alignment" "${common[@]}" \
  -M hisat2 -j 1-7,11-12 --retention-policy pruned 2>&1 | tee "$TESTROOT/alignment-run.log"
run_omnom rna -i "$FIX/salmon" "${common[@]}" \
  -M salmon -j 12 --rerun-selected-steps 2>&1 | tee "$TESTROOT/salmon-de-only.log"

HANDOFF="$TESTROOT/explorer-handoff"
mkdir "$HANDOFF"
"$MICROMAMBA_EXE" run -p "$TESTROOT/env-main" \
  python scripts/validation/rna_quant_acceptance.py verify --root "$FIX" \
  > "$HANDOFF/acceptance.json"

cp "$FIX/salmon/DE_calling/salmon.results.zip" "$HANDOFF/"
cp "$FIX/alignment/DE_calling/alignment.results.zip" "$HANDOFF/"
git rev-parse HEAD > "$HANDOFF/pipeline-commit.txt"
(
  cd "$HANDOFF"
  sha256sum salmon.results.zip alignment.results.zip acceptance.json pipeline-commit.txt > SHA256SUMS
)
cat "$HANDOFF/acceptance.json"
printf 'Explorer-overdracht: %s\n' "$HANDOFF"
```

De verifier controleert plan, vier biologische kolommen, index- en
bronchecksums, de directe vergelijking met tximport en DESeq2,
Explorer-discovery en de werkelijk actieve geheugenhandhaving. Voor de
geforceerde stap 12 controleert hij de rungebonden workerlogs op een uitgevoerde
DE-job en afwezigheid van quant- of importjobs. Bewaar bij een fout de
controllerlogs en exitstatus. Deel de overdrachtsmap zodra de verifier PASS
meldt. De twee projecten op Beast blijven bewaard voor diagnose.

### Acceptatie in DE Explorer op de Mac

Neem `explorer-handoff/` over en controleer de hashes met
`shasum -a 256 -c SHA256SUMS`. Pak elk ZIP apart uit onder
`Salmon/DE_calling/` en `Alignment/DE_calling/`. Open beide uitgepakte
projecten met de afgesproken macOS Explorer-build. Leg de appversie en
pipelinecommit vast.

- Controleer de vier biologische monsters, het contrast
  `treated_vs_control` en de richting in de legenda. Vergelijk bij ieder
  project de getoonde tabelwaarden met zijn eigen DESeq2-TSV, waaronder
  `gene000`, dat in beide routes een positief effect hoort te hebben.
- Controleer voor beide projecten PCA, heatmap en volcano, plus een TSV- en
  PDF-export via het native opslagvenster. Vergelijk ook de geëxporteerde
  TSV met de brontabel van dezelfde route. Enrichment staat uit in deze
  fixture en geeft een lege toestand. Open de projecten achtereenvolgens
  in één sessie en controleer welke metadata en resultaten geladen worden.
- De werkelijke index, FASTQ's en BAM's blijven bij de pipeline. De
  app leest voltooide resultaten. De statistische vergelijking gebeurt op
  Beast en de Mac-test controleert de weergave en export van die resultaten.

### Vergelijking op echte RNA-FASTQ's

Koen draaide op Beast zes paired-end HBR/UHR-bibliotheken met gedeelde
voorbewerking en GRCh38. Voor `HBR_vs_UHR` waren er 379 gedeelde gen-ID's.
Bij de 341 gedeelde genen met `baseMean ≥ 10` in beide routes was Spearman ρ
voor de log2-fold-changes 0,967. Alle 144 genen uit die groep met
`|log2FC| ≥ 1` in beide routes hadden dezelfde richting. Bij `padj < 0,05`
en `|log2FC| ≥ 1` waren er 195 significante genen met Salmon en 183 met
HISAT2 + featureCounts, waarvan 159 in beide. Na afloop nam de Salmon-map
234 MiB in, de alignmentmap 218 MiB, de gedeelde voorbewerking 131 MiB en
de referentiemap 11,17 GiB. Looptijd en piekopslag vallen buiten deze cijfers.

## 10. Vervolgvragen na de functionele oplevering

**Lokale benchmark.** Er is geen prestatiedrempel voor de eerste implementatie afgesproken. Voor een latere vergelijking zijn HISAT2 + featureCounts, Salmon + tximport en kallisto + tximport de drie armen. Gebruik dezelfde reads, trimmer, annotatie, biologische eenheden en DE-configuratie. Vergelijk gelijke eindpunten zonder tracks, en rapporteer een volledige alignmentrun inclusief tracks apart. Meet eenmalige indexbouw, verwerking vanaf trimmed FASTQ en de gehele run tot DE/Explorer afzonderlijk. Registreer walltime, CPU-uren, procesboomgeheugen, tijdelijke piek op project- én scratchvolume, eindbytes en gedeelde indexbytes. Varieer threads en monsterparallelisme binnen hetzelfde budget en onderscheid koude en warme indexcache. Vergelijk daarnaast gen- en effectschattingen op de vastgelegde muis-RNA-data en een gepinde PE-dataset, bijvoorbeeld de gepaarde donorvergelijkingen uit airway. [Publieke airway-dataset](https://bioconductor.org/packages/release/data/experiment/vignettes/airway/inst/doc/airway.html)

**macOS.** Toolbeschikbaarheid op Apple Silicon maakt een native proef mogelijk. Voor ondersteunde uitvoering zijn een aparte arm64-lock, passende CPU/RAM-handhaving en geteste interrupt- en herstelpaden nodig. De bestaande macOS Explorer kan voltooide Linux-resultaten al via het gebruikelijke resultatencontract openen. Een besluit over native pipeline-uitvoering volgt later.
