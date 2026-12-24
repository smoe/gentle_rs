# P0: EPDnew Human 006 als lokale Promotorquelle

**Datenprüfung, 19.12.2026.** Die absoluten TSS-Koordinaten stimmen über die
geprüften Formate hinweg überein. Relative Querverweise widersprechen ihnen
häufig. Die Zuordnung zu Ensembl-Genen ist lückenhaft.
Die Abfrage „Welche Promotoren führt EPD unter TP73?“ hat **drei** Treffer.
„Welche Promotoren sind direkt mit ENSG00000078900 verknüpft?“ hat **zwei**.
Das sind verschiedene Fragen. Keine der beiden Antworten belegt Aktivität in
einer bestimmten Probe.

Quelle: EPD group, SIB Swiss Institute of Bioinformatics,
[EPDnew H_sapiens, Release 006](https://epd.expasy.org/ftp/epdnew/H_sapiens/006/),
[Human, kodierendes Modul](https://epd.expasy.org/epd/human/human_database.php),
TaxID 9606, hg38, GENCODE v28. [Formatbeschreibung](https://epd.expasy.org/ftp/epdnew/README)
und [Lizenz](https://epd.expasy.org/ftp/epdnew/EPDnew_Copyright).
Eigene Auszählung und Umrechnung der veröffentlichten Dateien, ohne Änderungen
an den Originaldaten. Nicht abgefragt: nichtkodierendes Modul, Expressionsdaten
und sonstige Organismen. Kein GENtle-Import, keine unabhängige biologische
Validierung und keine Zuordnung zu einem geladenen Projekt.

## Sollwerte für die vier Gene

Exakte Symbole in Spalte 2 von `db/gene_description.txt`, danach Verknüpfung
über die vollständige Promotor-ID. Jede Zeile ist ein repräsentativer
Transkriptionsstart (TSS) vom EPD-Typ `region`. Koordinaten auf der genomischen
Vorwärtsachse, auch für den Minusstrang. Das Intervall einer einzelnen Base
ist `[TSS0, TSS1)`; TSS1 ist zugleich die Position in 1-basierter Anzeige.

| Symbol | Promotor | hg38 | RefSeq | Strang | TSS0 | TSS1 | Direkte Ensembl-Gen-ID |
|---|---|---|---|:---:|---:|---:|---|
| TP73 | TP73_1 | chr1 | NC_000001.11 | + | 3652515 | 3652516 | ENSG00000078900 |
| TP73 | TP73_3 | chr1 | NC_000001.11 | + | 3690671 | 3690672 | ENSG00000078900 |
| TP73 | TP73_2 | chr1 | NC_000001.11 | + | 3698045 | 3698046 | fehlt |
| TP53 | TP53_1 | chr17 | NC_000017.11 | - | 7687486 | 7687487 | ENSG00000141510 |
| TP53 | TP53_2 | chr17 | NC_000017.11 | - | 7687594 | 7687595 | ENSG00000141510 |
| PATZ1 | PATZ1_2 | chr22 | NC_000022.11 | - | 31345727 | 31345728 | ENSG00000100105 |
| PATZ1 | PATZ1_3 | chr22 | NC_000022.11 | - | 31346322 | 31346323 | ENSG00000100105 |
| PATZ1 | PATZ1_1 | chr22 | NC_000022.11 | - | 31346573 | 31346574 | ENSG00000100105 |
| E2F1 | E2F1_1 | chr20 | NC_000020.11 | - | 33686382 | 33686383 | ENSG00000101412 |

Die direkte Rücksuche nach den vier Gen-IDs ergibt genau die acht Zeilen
mit ID. Im Primäreintrag zu `TP73_2` steht ein Transkriptverweis
(`EnsemblT; ENST00000604194`), aber kein Ensembl-Genverweis. Keine Zuordnung
aus benachbarten Promotoren oder einem Transkript ergänzen. Das Suffix einer
EPD-ID ist keine genomische Sortiernummer: Bei PATZ1 ist die Reihenfolge nach
aufsteigender Position 2, 3, 1.

Zur Sichtprüfung: [TP73_1](https://epd.expasy.org/cgi-bin/epd/get_doc?db=hgEpdNew&format=text&entry=TP73_1),
[TP53_1](https://epd.expasy.org/cgi-bin/epd/get_doc?db=hgEpdNew&format=text&entry=TP53_1),
[PATZ1_1](https://epd.expasy.org/cgi-bin/epd/get_doc?db=hgEpdNew&format=text&entry=PATZ1_1)
und [E2F1_1](https://epd.expasy.org/cgi-bin/epd/get_doc?db=hgEpdNew&format=text&entry=E2F1_1).
Die Webansichten ersetzen keine Dateiprüfung.

## Abgleich für das ganze Modul

1. BED an Leerraum, SGA und `db/`-Tabellen an Tabulatoren trennen. Die
   Original-IDs als Schlüssel verwenden, nicht Zeilenfolge oder Namenspräfix.
   BED, SGA, Koordinaten-, Symbol- und Motivtabelle haben genau dieselben
   29.598 eindeutigen IDs. Die Motivtabelle hat zusätzlich eine Kopfzeile
   mit `#Name` und `TATA-box`; alle vier Motivspalten enthalten 0 oder 1.
2. Sämtliche BED-Zeilen: acht Felder, Fensterbreite 60, markierter Abschnitt
   11 Basen, auf Plus rechtsbündig, auf Minus linksbündig. Der konstante
   Score 900 ist kein Maß für Evidenz. Es gibt 29.512 verschiedene Kombinationen
   aus Contig, Strang und Position. Bei 86 davon teilen sich je zwei IDs
   dieselbe Position. Nicht nach Koordinate deduplizieren.
3. Für jede ID Strang und TSS1 gegen SGA und `db/promoter_coordinate.txt`
   vergleichen. Contigs über die vollständigen, versionierten RefSeq-Namen der
   [UCSC-Tabelle für hg38](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.chromAlias.txt)
   abgleichen. Für alle 24 vorkommenden Chromosomen zusammen: **0 Abweichungen**.
   Eine zweite Rechnung nur mit den äußeren BED-Grenzen, ohne `thick`-Felder,
   ergab ebenfalls 0 Positionsabweichungen gegenüber SGA.
4. Die 29.598 Datensätze der Primärdatei `.dat` (jeweils Release 006) über
   `ID` zuordnen. `FP` (Accession, Strang, TSS1), `GN` (Symbol), die Menge
   direkter `DR Ensembl`-Gen-IDs und `DR UCSC` für hg38 stimmen mit den
   jeweiligen Tabellen überein. Die Primärdatei ergänzt keine fehlenden
   ENSG-Verweise. Für P1 ist daher kein eigener `.dat`-Import nötig.

| Strang | Zeilen | TSS1 aus BED | Gegenrechnung | hg38-Wert in `promoter_ucsc.txt` |
|---|---:|---|---|---|
| + | 15198 | `thickStart + 1` | `start + 50` | `TSS1 - 1` |
| - | 14400 | `thickEnd` | `end - 49` | `TSS1` |

Die UCSC-Tabelle enthält 29.598 hg38- und 29.589 hg19-Zeilen. Erst nach
Assembly filtern, dann nach ID zuordnen. Kein pauschales „plus eins“ für
diese Spalte. Die Gegenrechnung überprüft das Dateiformat, nicht die
Referenzidentität einer anderen Sequenz. Die Koordinatentabelle enthält
26.245 `region`, 2.756 `multiple`, 587 `single` und 10 `unclassified`.

## Relative Verweise nicht als Koordinaten verwenden

Laut [EPD-Formatbeschreibung, DR-Beispiel 1](https://epd.expasy.org/ftp/epdnew/README)
ist die Klammerzahl in `DR EPD` die relative Position des genannten Ziels in
Transkriptionsrichtung. Für jeden gerichteten Verweis auf demselben Contig
und Strang gilt als Gegenrechnung: `Ziel-TSS1 minus Ausgangs-TSS1`, auf dem
Minusstrang mit umgekehrtem Vorzeichen. Zwei Auswertungen, einmal über
`FP` und einmal über SGA, liefern das gleiche Ergebnis:

| Ausgang | Ziel | DR EPD (bp) | Aus absoluten Starts (bp) |
|---|---|---:|---:|
| TP73_1 | TP73_2 | +38156 | +45530 |
| TP73_1 | TP73_3 | +45530 | +38156 |
| TP53_1 | TP53_2 | +108 | -108 |
| PATZ1_1 | PATZ1_2 | +595 | +846 |
| PATZ1_1 | PATZ1_3 | +846 | +251 |

Modulweit waren alle 45.342 gerichteten Verweise vergleichbar. 7.452
stimmen überein, bei 8.710 unterscheidet sich nur das Vorzeichen und bei
29.180 auch der Betrag. Das sind **Verweise, keine 37.890 fehlerhaften
Promotoren**. Die Ursache ist nicht geklärt. `E2F1_1` hat keinen solchen
Verweis. Keine IDs vertauschen oder Originalwerte still korrigieren.
Für die Suche die ID-Tabellen nutzen; spätere Abstände aus den geprüften
absoluten Positionen ableiten, nicht aus `DR EPD`.

## Was eine Genabfrage aussagen kann

- **Symbol:** 16.455 verschiedene, nicht leere Release-Symbole, je Promotor
  genau ein Eintrag. 509 Beschreibungen sind leer; das Symbol bleibt nutzbar.
  Symboltreffer nach exaktem Release-Namen auflisten, nicht als Nachweis
  einer eindeutigen heutigen Genidentität interpretieren.
- **Gen-ID:** 27.064 Tabellenzeilen, 27.060 verschiedene Paare aus Promotor
  und Gen-ID. Alle Promotor-IDs der Tabelle kommen im BED vor. Es gibt
  15.552 verschiedene ENSG-IDs, hier ohne Versionssuffix. Vier wiederholte
  Paare sind keine zusätzlichen Treffer.
- **Mehrfachbezüge:** 2.564 Promotoren ohne direkte Gen-ID, 27.011 mit einer,
  20 mit zwei und 3 mit drei. Nicht in eine einfache ID-zu-ID-Tabelle einlesen.
  Acht Symbole sind mit mehreren Gen-IDs verknüpft, vier Gen-IDs mit mehreren
  Symbolen. Bei mehrdeutiger Genidentität alle Kandidaten zeigen, keine
  automatische Auswahl. Beispiel: `PRSS50_1`.
- **Vollständigkeit:** Eine vollständig gelesene und über vorab festgelegte
  Hashes gebundene Datei kann inhaltlich lückenhaft sein. Getrennt berichten:
  Dateiprüfung, Treffer des gewählten Schlüssels und Abdeckung der Genverweise.
  Auch bei null ENSG-Treffern nur „keine direkte Zuordnung in dieser Tabelle“
  melden, nicht „keine Promotoren“. Die Zuordnung darf keine Voraussetzung
  für die Suche nach einem Release-Symbol sein.

Die [drei veröffentlichten Errata](https://epd.expasy.org/ftp/epdnew/H_sapiens/006/errata/)
betreffen nicht die neun Kontroll-IDs. Sie warnen vor `FAM182B_1`
(Modul/Strang), `SEPT8_1` (Zuordnung) und `TXNIP_2` (Duplikat).
Die Rohzählung enthält diese IDs. Warnungen separat erhalten, Datensätze nicht
stillschweigend korrigieren oder als unabhängige Bestätigung zählen.

## Bezug und Prüfsummen

Die relativen Dateinamen beziehen sich auf das oben verlinkte Release-Verzeichnis,
außer `hg38.chromAlias.txt` (UCSC-Link oben). SHA-256 über die jeweiligen
Dateibytes nach HTTP-Transportdekodierung, ohne Text- oder Zeilenendenkonvertierung.
Zeilen einschließlich Kopfzeilen. Dies sind lokal beobachtete Vergleichswerte,
keine vom Anbieter signierten Prüfsummen. Kein Originaldatensatz ist eingecheckt.

| Datei | Bytes | Zeilen | SHA-256 |
|---|---:|---:|---|
| `Hs_EPDnew_006_hg38.dat` | 18358983 | 724285 | `88cfaf67ce2ad7a84ac5be779a54e9ded443e626137936526e37a839a06f0447` |
| `Hs_EPDnew_006_hg38.bed` | 1676348 | 29598 | `3ecac81b26ed99cc4d91e84f9dedd123de250a42981920d8d065e09c2ca114f8` |
| `Hs_EPDnew_006_hg38.sga` | 1140769 | 29598 | `9b800362010198aa123943e21d2402ab3a3af247b4c04014f683cf92a6004a9b` |
| `db/promoter_coordinate.txt` | 1797497 | 29598 | `69f921e12e3e8ccc50a89f0f5090ce5d176d0c265078401d357b0298c9227762` |
| `db/promoter_ensembl.txt` | 659590 | 27064 | `a06ad839dd09a7ae211515abec5eb9b08c9e9cf7bc6b46042f06d1ddc1f93dd4` |
| `db/gene_description.txt` | 1409922 | 29598 | `5596af6893a49aa6331b88247c1cf612dcab27fa1f86a000cebcaf185b55966e` |
| `db/promoter_motifs.txt` | 485293 | 29599 | `1e7692f5368816e7e777e910a04065f02c6d4318be6f073c17c6bd20d3a628b0` |
| `db/promoter_ucsc.txt` | 1779732 | 59187 | `7a65ad6b68980b6a11930d86665e3a28846d563d3ca4da88b739da47befb802a` |
| `errata/FAM182B_1.err` | 274 | 4 | `6f30d2c74495169b3a55f11bad967c09d53fd075624220a99ada8a1c3e227c8e` |
| `errata/SEPT8_1.err` | 217 | 3 | `98b759dd0921f06c167c31c25ba4c59307adcafd73a4f7bbcb60dbb5eedeac4d` |
| `errata/TXNIP_2.err` | 89 | 1 | `04013851c47207c068f48627ac16ca52be02488a38c16276ab8e33b7a0661ae3` |
| `hg38.chromAlias.txt` | 27287 | 455 | `17b722eba14273aa36b9b490762f9ef079af298f0fadf9669623fbf96493c802` |

## GENtle-Abnahme mit den Originaldateien

Am 21. Dezember 2026 wurden die oben benannten Originaldateien auf einem
Arbeitszweig direkt ab `f29437d70617505b302e7540d3dbbc81a1e55e22` erneut
geprüft. Vor dem Test stimmten SHA-256 und Zeilenzahl für BED, Motiv-, Symbol-
und Ensembl-Tabelle sowie `hg38.chromAlias.txt` mit der Tabelle oben überein.
Die Originaldateien blieben außerhalb des Git-Baums.

- die vier `tata_epd_`-Regressionen liefen **4/4** grün, darunter der nur bei
  gesetzten Originalpfaden aktive Test;
- der vollständige Human-006-P0-Test lief explizit mit `--ignored` **1/1** grün;
- der Vergleich aller 24 primären Chromosomen mit der UCSC-Aliastabelle lief
  explizit mit `--ignored` **1/1** grün;
- die übrigen Promotorreferenztests liefen **19/19**, der CLI-Test **1/1** grün.

Diese Zahlen betreffen den damaligen Leser, nicht die spätere TATA-Projektion
mit Manifestpflicht. Ein früherer grüner Lauf ohne belegte Originalpfade zählt
nicht als Originaldatenprüfung.

### Abnahme P1 bis P6

Separater Offline-Lauf am 21.12.2026 auf macOS 27.3 arm64, Build
`1797853850317`, GUI und CLI aus `11cb049e3f0f4cfe934e7a16284911e986fb7c6f`.
Human 006 wie oben, Projektloci aus **Human GRCh38 Ensembl 113** mit dem
zugehörigen Manifest. Beide Anker lagen vorwärts. Die annotierten Starts
wurden unabhängig aus der GTF, die Intervalle aus FASTA/FAI und die EPD-Starts
aus den Originaltabellen gegengeprüft.

| Locus (1-basiert, inklusiv) | Symbol / direkte Gen-ID | Verschiedene annotierte Starts | Abstände |
|---|---:|---:|---:|
| TP73, chr1:3652516..3736201 (+) | 3 / 2 | 10 | 30/30 |
| PATZ1, chr22:31325804..31346346 (-) | 3 / 3 | 5 | 10/10 |

Für `TP73_2` blieb die Gen-ID leer. `PATZ1_1` lag außerhalb des Locus:
Nachschlagetreffer, keine lokale Position und kein Abstand. Auf Minus ergab
`PATZ1_3` +23 bp zu 31346346 und -91 bp zu 31346232. Ein fremdes Manifest
und eine geänderte Projektbase verhinderten den Vergleich, nicht die Suche.

**Nativ nur TP73:** Ordnerwahl, getrennte Suche und Vergleich, Quellen,
Navigation zur Karte, Abbruch, verworfene Vorschau und Export geprüft.
Suche und Export ließen das Projekt unverändert. GUI und CLI lieferten
bytegleiche Dateien (SHA-256 JSON
`de007bc61eb42dba53209c0f7534316c31868474d4a7db4947be02f89d93cbcb`,
TSV `0898bf60f4e4eab635c717b08ed750ed1c8a53e567f60211d946f021e756c848`).
Nur die gewählten Marker `TP73_1` und `TP73_2` wurden übernommen. Undo/Redo,
Speichern, Wiederöffnen und atomare Ablehnung einer gemischten Auswahl mit
Duplikat waren erfolgreich. Separates Scrollen änderte den Anzeigeversatz.

**Grenzen:** Damals 32 von 33 automatisierten Tests bestanden; der
Headless-Navigationstest verwarf Texturänderungen (Korrektur `3eb19dc7`).
Das lokale Ensembl-116-Manifest scheiterte an der historischen FASTA-URL
(eng begrenzte Korrektur `5d767b6c`). Die identische FASTA-Prüfsumme von
113 und 116 belegt keine identische GTF. Dieser Lauf belegt weder einen
116-Vergleich noch eine native PATZ1- oder Windows-Abnahme.

**Nachprüfung der Belege am 24.12.2026:** Die beiden Intervalle wurden per
FAI erneut aus der lokalen 113-FASTA gelesen. Ihre SHA-256-Werte auf der
genomischen Vorwärtsachse stimmen mit beiden archivierten CLI-Berichten
überein. Die 40 protokollierten Abstände wurden aus den beiden Positionsspalten
mit Strangvorzeichen nachgerechnet; auch die obigen Exportprüfsummen wurden
erneut verglichen. Das ist keine neue GUI- oder EPD-Originaldatenabnahme.

### TATA-Referenzprüfung am 24.12.2026

macOS 27.3 arm64, lokaler Arbeitsstand auf
`762d23895060c74718e351790f6beb8aed75fce7`. Mit
`cargo test --locked --offline --lib -j1 -- tata_ promoter_reference epd_ui`
bestanden 46 Tests, darunter alle sieben EPD-UI-Tests. Der separat ausgeführte
CLI-Test zur Projektneutralität bestand ebenfalls. Die Referenztests verwenden
synthetische Präparationen, auch für den Wechsel der Prüfsumme bei identischen
lokalen Basen. Der erste Lauf enthielt noch die alten Berichts-Hashes; nach
Prüfung der Positionen und Klassen wurden beide Sollwerte für die zusätzliche
Referenzbindung aktualisiert.

**Drei Originaldatenprüfungen ignoriert:** TATA-Dateien, P0-Tabellen und
UCSC-Aliase. Der temporäre Release-Ordner war nicht mehr vorhanden. Die
Gegenprobe mit explizitem `--ignored` ohne BED-Variable brach wie vorgesehen
ab; sie zählt nicht als Originaldatenlauf.

### Reproduktion

Für wiederholte Prüfungen die unveränderten Dateien einschließlich `db/` und
`hg38.chromAlias.txt` dauerhaft außerhalb des Checkouts und von `/tmp` aufbewahren,
z. B. unter `$HOME/GENtle-data/EPDnew/H_sapiens/006`. `EPD_DIR` auf den
tatsächlichen Release-Ordner setzen. Nach Prüfsummenabgleich aus dem Checkout:

```sh
cargo test --locked --offline --lib tata_epd_
GENTLE_TEST_EPD_BED="${EPD_DIR:?}/Hs_EPDnew_006_hg38.bed" \
GENTLE_TEST_EPD_MOTIFS="$EPD_DIR/db/promoter_motifs.txt" \
cargo test --locked --offline --lib tata_epd_published_files_opt_in -- --ignored
```

Stand, tatsächliche Testanzahl und gesetzte Eingaben protokollieren.
Der erste Befehl ignoriert den Originaldatentest auch bei gesetzten Variablen.
Der zweite muss genau einen Test ausführen. Er verlangt beide Pfade und prüft
Hashes, Zeilenzahlen, ID-Abdeckung sowie die TSS von TP73_1 und PATZ1_1.
Das ist eine Leserprüfung, kein Projektvergleich. Der synthetische
Golden-Test bindet beide Orientierungen einschließlich der geprüften Referenz;
lokale Pfade und abgeleitete Berichtskennungen werden nur im Test normalisiert.

Für [P1](cli/promoters.md#local-epdnew-promoter-references) zusätzlich:

```sh
cargo test --locked --offline --lib --bin gentle_cli promoter_reference
GENTLE_TEST_EPD_006_DIR="${EPD_DIR:?}" \
cargo test --locked --offline --lib promoter_reference_epdnew_006_p0 -- --ignored
cargo run --locked --offline --bin gentle_examples_docs -- parity-matrix-check
cargo check --locked --offline -q
```

Der zweite Befehl muss einen Originaldatentest ausführen. Er erwartet BED,
`db/gene_description.txt` und `db/promoter_ensembl.txt` mit obigen Prüfsummen.
Keine SGA-, DAT- oder Motivdatei ist für die neue Suche notwendig. Der
TATA-Leser benötigt die Motivdatei weiterhin.

Für [P2](cli/promoters.md#compare-with-annotated-starts-in-a-loaded-locus)
enthält der Filter `promoter_reference` auch die synthetischen Locusfälle.
Die 24 primären Chromosomen gegen die oben benannte lokale UCSC-Datei prüfen:

```sh
GENTLE_TEST_EPD_006_DIR="${EPD_DIR:?}" \
cargo test --locked --offline --lib promoter_reference_locus_p0_chromosomes -- --ignored
```

### Weiterhin offen

Den [TATA-Pfad mit Manifest](tata_box_evidence.md#optional-epdnew-inputs)
an einem echten Projektlocus prüfen. Dafür BED, Motivtabelle und genau die
zur Extraktion gehörende Präparation verwenden. Die obige Abnahme des
EPD-Promotorvergleichs ersetzt weder diese Prüfung noch eine erneute
Abnahme des aktuellen Builds.
