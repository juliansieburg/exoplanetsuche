# Suche nach Exoplaneten-Kandidaten in TESS-Daten

## Zusammenfassung

Pipeline mit `lightkurve` (Download/Flattening der TESS-Lichtkurven) und
`transitleastsquares` (TLS, Periodensuche) auf öffentlichen TESS-SPOC-2min-Daten.
Zunächst wurde die Methode an einem bekannten Planeten validiert (Phase 1),
danach auf 50 bislang nicht als TOI gelistete Sterne angewendet (Phase 2).

**Ergebnis:** Von 50 durchsuchten Sternen zeigen 30 ein TLS-Signal mit SDE > 9
und ≥ 3 Transits. Nach Fehlalarm-Prüfung (Odd/Even-Tiefe, sekundäre Eklipse,
Katalogabgleich, Gaia-Nachbarsterne, Transitdauer-Plausibilität) bestehen
**2 von 30 Kandidaten** alle automatischen Checks – beide Signale sind jedoch
nur marginal signifikant (SDE knapp über der Schwelle, im Auge kaum vom
Rauschen zu unterscheiden) und gelten hier **nicht als bestätigte Planeten**,
sondern als die einzigen Kandidaten, die eine genauere Nachprüfung verdienen.

---

## Phase 1: Validierung an Pi Mensae (TIC 261136679)

TESS-Daten (120s-Kadenz, 24 Sektoren) geladen, geflattet (`window_length=401`)
und mit TLS durchsucht (Periodenbereich 0.5–15 Tage).

| Größe | Ergebnis | Literaturwert (Pi Men c) |
|---|---|---|
| Periode | 6.2679 d | 6.2679 d |
| SDE | 147.8 | – |
| Transits | 93 | – |

Der bekannte Planet Pi Men c wurde exakt wiedergefunden (Abweichung < 0.001 d).
Das bestätigt, dass Download → Flatten → TLS-Pipeline grundsätzlich funktioniert.

![Periodogramm Pi Men](phase1/pi_men_periodogram.png)
![Gefaltete Lichtkurve Pi Men](phase1/pi_men_folded.png)

---

## Phase 2: Suche auf 50 Sternen

### Sternauswahl

- Tmag 9–12, aus der südlichen TESS-"Continuous Viewing Zone" (eklipt. Breite
  −90° bis −78°) gewählt, damit die Bedingung "≥ 3 Sektoren" zuverlässig
  erfüllt ist, ohne den gesamten TIC-Katalog durchsuchen zu müssen.
- Von 319 geprüften Sternen wurden 50 ausgewählt, die **nicht** in der
  aktuellen ExoFOP-TOI-Liste (7835 Einträge) stehen und tatsächlich ≥ 3
  Sektoren an 120s-SPOC-Daten besitzen.
- Liste: `results/phase2/selected_stars.csv`.

### TLS-Suche

Für jeden Stern: Download aller 120s-SPOC-Sektoren, Stitching, Flatten
(`window_length=401`), TLS im Bereich 0.5–15 Tage. Kandidaten mit **SDE > 9**
und **≥ 3 Transits** wurden behalten → **30 von 50 Sternen** (60 %).

Rohdaten: `results/phase2/tls_results.csv`.

### Auffälligkeit: Häufung kurzer Perioden um 0.65–1.5 Tage

Mehrere *unabhängige* Sterne zeigen TLS-Signale mit nahezu identischen
Perioden um 0.65 d (TIC 141914317, 41483281, 177118923, 389920400 – alle
0.654–0.659 d) bzw. im Bereich 0.9–1.5 d. Dass dieselbe Periode bei mehreren,
physikalisch nicht verbundenen Sternen auftritt, ist kein astrophysikalisches,
sondern ein **instrumentelles** Muster (vermutlich Restsystematik aus
Streulicht/Pointing-Jitter, die vom einfachen Flatten nicht vollständig
entfernt wird). Diese Signale wurden nicht gesondert durch die Vetting-Logik
markiert, sind aber bei der Bewertung der "heißen" kurzperiodischen Kandidaten
in der Tabelle unten zu berücksichtigen.

### Fehlalarm-Prüfung (Vetting)

Für alle 30 Kandidaten automatisiert geprüft:

| Check | Kriterium | Anzahl betroffen |
|---|---|---|
| Sekundäre Eklipse (Phase 0.5) | Signifikanz > 5σ | 20 |
| Heller(er) Gaia-Nachbar < 1′ | Δmag < 5 | 14 |
| Transitdauer unplausibel | > 1.5× erwartete max. Dauer (kreisförmige Bahn) | 11 |
| In VSX (bekannter veränderlicher Stern) | Treffer im VizieR-Katalog B/vsx/vsx | 6 |
| Odd/Even-Tiefenunterschied | > 3σ | 3 |
| Transittiefe zu groß | > 2 % (Doppelstern-typisch) | 2 |
| In TOI-Liste / NASA Exoplanet Archive / SIMBAD (klassifizierte Variable) | – | 0 |

**28 von 30 Kandidaten** haben mindestens eine dieser Red Flags und sind damit
sehr wahrscheinlich Fehlalarme (meist bedeckungsveränderliche Doppelsterne
oder instrumentelle Systematik). Details: `results/phase2/vetting_results.csv`.

### Vollständige Kandidatentabelle (sortiert nach SDE)

| TIC ID | P [d] | SDE | Transits | Tiefe [ppm] | Odd/Even [σ] | Sek.Eklipse [σ] | Verdikt |
|---|---|---|---|---|---|---|---|
| 349835367 | 3.3408 | 271.4 | 140 | 350109 | 0.94 | 14780.7 | Fehlalarm: Tiefe zu groß, Sek.Eklipse, in VSX |
| 141914317 | 0.6558 | 104.3 | 707 | 195402 | 2.53 | 234.7 | Fehlalarm: Tiefe zu groß, Sek.Eklipse, in VSX, heller Nachbar |
| 41483281 | 0.6590 | 98.1 | 1022 | 1491 | 0.28 | 132.7 | Fehlalarm: Sek.Eklipse, in VSX |
| 177118923 | 0.6539 | 58.9 | 963 | 163 | 1.00 | 16.9 | Fehlalarm: Sek.Eklipse, heller Nachbar |
| 176872638 | 1.5299 | 25.8 | 401 | 122 | 0.61 | 22.8 | Fehlalarm: Sek.Eklipse |
| 350298948 | 14.2741 | 19.3 | 37 | 472 | 17.38 | 39.9 | Fehlalarm: Odd/Even, Sek.Eklipse, Dauer unplausibel |
| 279323744 | 12.7596 | 14.3 | 58 | 329 | 1.72 | 23.7 | Fehlalarm: Sek.Eklipse, heller Nachbar, Dauer unplausibel |
| 41259321 | 11.3314 | 14.1 | 28 | 623 | 2.88 | 28.4 | Fehlalarm: Sek.Eklipse, heller Nachbar, Dauer unplausibel |
| 271972405 | 12.6650 | 12.7 | 34 | 321 | 1.15 | 0.9 | Fehlalarm: heller Nachbar |
| 30931197 | 13.7894 | 12.5 | 14 | 659 | 13.77 | 22.3 | Fehlalarm: Odd/Even, Sek.Eklipse, in VSX, heller Nachbar, Dauer unplausibel |
| 389920400 | 0.6550 | 12.4 | 316 | 152 | 0.81 | 8.0 | Fehlalarm: Sek.Eklipse, heller Nachbar, Dauer unplausibel |
| 300515837 | 13.5207 | 12.2 | 58 | 141 | 0.54 | 2.6 | Fehlalarm: heller Nachbar |
| 260300211 | 5.4599 | 11.2 | 109 | 193 | 0.33 | 1.9 | Fehlalarm: heller Nachbar |
| 348960917 | 1.0935 | 11.1 | 231 | 253 | 0.80 | 5.8 | Fehlalarm: Sek.Eklipse |
| 167166946 | 2.0029 | 10.7 | 275 | 57 | 0.42 | 5.3 | Fehlalarm: Sek.Eklipse, heller Nachbar |
| 55399549 | 2.9386 | 10.5 | 147 | 136 | 0.03 | 4.0 | Fehlalarm: Dauer unplausibel |
| 142084762 | 7.4164 | 10.4 | 59 | 348 | 0.33 | 1.8 | Fehlalarm: heller Nachbar, Dauer unplausibel |
| 220480450 | 1.2371 | 10.1 | 544 | 57 | 0.51 | 5.8 | Fehlalarm: Sek.Eklipse |
| 407621029 | 1.9356 | 10.0 | 256 | 116 | 0.57 | 3.7 | Fehlalarm: in VSX |
| **349376399** | **2.9238** | **10.0** | **58** | **414** | **0.57** | **3.2** | **besteht alle Checks** |
| **306472525** | **5.0932** | **9.9** | **93** | **125** | **0.99** | **3.0** | **besteht alle Checks** |
| 167306154 | 3.3472 | 9.8 | 209 | 223 | 2.04 | 4.0 | Fehlalarm: heller Nachbar |
| 300242972 | 0.7998 | 9.6 | 329 | 92 | 0.82 | 5.6 | Fehlalarm: Sek.Eklipse, heller Nachbar |
| 167164880 | 1.4426 | 9.6 | 106 | 244 | 0.97 | 5.3 | Fehlalarm: Sek.Eklipse, heller Nachbar |
| 38811785 | 0.9168 | 9.4 | 230 | 90 | 1.45 | 5.6 | Fehlalarm: Sek.Eklipse |
| 220421998 | 1.0951 | 9.4 | 385 | 96 | 1.12 | 5.8 | Fehlalarm: Sek.Eklipse, Dauer unplausibel |
| 55455221 | 4.5259 | 9.3 | 157 | 86 | 1.19 | 3.1 | Fehlalarm: Dauer unplausibel |
| 55454149 | 1.4987 | 9.3 | 443 | 39 | 0.72 | 5.8 | Fehlalarm: Sek.Eklipse |
| 220398575 | 0.9111 | 9.0 | 430 | 111 | 0.32 | 5.2 | Fehlalarm: Sek.Eklipse, Dauer unplausibel |
| 277300709 | 13.2528 | 9.0 | 20 | 620 | 7.25 | 18.4 | Fehlalarm: Odd/Even, Sek.Eklipse, in VSX, Dauer unplausibel |

---

## Die zwei verbliebenen Kandidaten

### TIC 349376399 (SDE 9.96, P = 2.9238 d)

- Sterntyp: Teff ≈ 5618 K (G/K-Stern), R⋆ ≈ 1.52 R☉, M⋆ ≈ 0.99 M☉
- Transittiefe ≈ 420 ppm → Planetengröße ≈ 3.4 Erdradien (Mini-Neptun-Größe)
- 58 Transits über die beobachteten Sektoren, Odd/Even- und
  Sekundäreklipse-Checks unauffällig, kein VSX/SIMBAD/TOI/Exoplanet-Archive-Treffer,
  kein hellerer Nachbar < 1′.

### TIC 306472525 (SDE 9.93, P = 5.0932 d)

- Sterntyp: Teff ≈ 3675 K (M-Zwerg), R⋆ ≈ 0.48 R☉, M⋆ ≈ 0.47 M☉
- Transittiefe ≈ 113 ppm → Planetengröße ≈ 0.55 Erdradien (kleiner als die Erde;
  nur wegen des kleinen Sterns überhaupt sichtbar)
- 93 Transits, alle Checks unauffällig, keine Katalogtreffer, kein
  hellerer Nachbar.

![TIC 349376399](phase2/plots/tic_349376399.png)
![TIC 306472525](phase2/plots/tic_306472525.png)

## Vertiefte, unabhängige Nachprüfung der zwei Kandidaten

Weil die beiden Signale oben nur gerade so die automatischen Schwellenwerte
überschritten haben, wurden sie danach noch einmal von Grund auf neu und
strenger geprüft – diesmal unter der Annahme **"es ist ein Fehlalarm, bis
die Daten das Gegenteil zeigen"**. Alle Rohdaten, Zahlen und zusätzlichen
Diagramme liegen in `results/vetting/` und in
[`results/vetting/bericht.md`](vetting/bericht.md). Im Folgenden die
wichtigsten Schritte in einfachen Worten.

### Ist der Stern schon bekannt?

Beide Sterne wurden in keiner einzigen der geprüften Datenbanken gefunden:
nicht in der TOI- oder CTOI-Liste (TESS-eigene Kandidatenlisten), nicht im
NASA Exoplanet Archive, nicht als bekannter veränderlicher oder Doppelstern
in SIMBAD, nicht in der Variablensternliste VSX und nicht im TESS-Katalog
für bedeckungsveränderliche Doppelsterne. Das schließt nichts aus, zeigt
aber: Es gibt keinen bekannten Grund, das Signal von vornherein für einen
Fehlalarm zu halten.

### Sieht man die einzelnen Transits?

Nein. Die Signale sind so schwach, dass ein einzelner Transit im Rauschen
der Messdaten komplett untergeht – man sieht ihn erst, wenn man sehr viele
Transits übereinanderlegt:

![Einzeltransite TIC 349376399, Sektor 87](vetting/tic349376399/sector_87_transits.png)

*Acht einzelne, acht Tage auseinanderliegende Durchgänge von TIC 349376399 in
Sektor 87 – der rosa Streifen markiert, wann ein Transit stattfinden sollte.
Mit bloßem Auge ist nichts zu erkennen, der Effekt ist viel kleiner als das
Punkt-zu-Punkt-Rauschen.*

Erst wenn man alle Transits (58 bzw. 93 Stück) aufeinanderlegt und mittelt,
wird eine Delle sichtbar:

![Transitform TIC 349376399](vetting/tic349376399/transit_shape.png)
![Transitform TIC 306472525](vetting/tic306472525/transit_shape.png)

*Gemittelte, gebinnte Lichtkurve um die erwartete Transitzeit (rosa Fläche)
für beide Kandidaten. Eine klare, konsistente Einsenkung ist zu sehen –
das Signal ist real in den Daten vorhanden, kein reiner Zufallstreffer der
Suchsoftware.*

### Ist die Tiefe bei jedem einzelnen Transit ungefähr gleich?

Ja. Trägt man die gemessene Tiefe jedes einzelnen Transits separat auf, so
streuen die Werte um einen gemeinsamen Mittelwert, wie es das Rauschen
allein erwarten lässt – es gibt keine auffälligen Sprünge zwischen
verschiedenen Beobachtungssektoren (Jahren):

![Tiefe pro Transit TIC 349376399](vetting/tic349376399/depth_per_transit.png)

*Jeder Punkt ist ein einzelner Transit, farblich nach TESS-Sektor sortiert.
Die gestrichelte Linie ist der gewichtete Mittelwert. Die Streuung passt zu
den Fehlerbalken – ein Zeichen für ein konsistentes, nicht zufällig
hereingerutschtes Signal.*

### Könnte es ein Doppelstern sein? (Odd/Even-Test und zweite Verdunkelung)

Bei einem bedeckungsveränderlichen Doppelstern sind die Verdunkelungen bei
geraden und ungeraden Durchgängen oft unterschiedlich tief (weil abwechselnd
der hellere und der dunklere Stern bedeckt wird), und es gibt meist eine
zweite, schwächere Verdunkelung auf der gegenüberliegenden Bahnseite. Beides
wurde explizit gesucht – und bei beiden Kandidaten **nicht gefunden**:

![Odd/Even TIC 349376399](vetting/tic349376399/odd_even_comparison.png)
![Volle Phase TIC 349376399](vetting/tic349376399/full_phase_secondary_search.png)

*Links: gerade (blau) und ungerade (orange) Transits sind innerhalb der
Fehlerbalken gleich tief. Rechts: über die komplette Umlaufbahn verteilt
gibt es außer beim erwarteten Haupttransit (rot) keine weitere, versteckte
Verdunkelung – auch nicht im "Sekundärfenster" (blau) bei halber Periode.*

### Hängt das Ergebnis von der verwendeten Software-Einstellung ab?

Um auszuschließen, dass die gemessene Tiefe nur ein Artefakt der eigenen
Pipeline ist, wurde sie mit einer kleineren und einer größeren
Foto­metrie-Apertur (dem Bildausschnitt, aus dem das Licht des Sterns
aufsummiert wird) sowie mit unterschiedlich starker Glättung der Lichtkurve
erneut gemessen:

![Apertur-Vergleich TIC 349376399](vetting/tic349376399/aperture_comparison.png)

*Die drei Aperturen (schwarz = Standard, blau = kleiner, rot = größer)
ergeben innerhalb der Fehlerbalken dieselbe Transittiefe. Auch unterschiedlich
starke Glättung (nicht abgebildet, siehe `results/vetting/systematics_summary.json`)
ändert das Ergebnis nicht wesentlich. Zusätzlich fällt kein einziger Transit
mit einem "Momentum Dump" (einem technischen Ereignis, bei dem die Sonde ihre
Lageregelung nachjustiert) zusammen, und der Himmelshintergrund zeigt keine
Verdunkelung zur Transitzeit.*

### Kommt das Licht wirklich vom Zielstern? (Nachbarsterne und Pixel-Analyse)

Im Umkreis von 2 Bogenminuten wurden mit Gaia alle Nachbarsterne gesucht.
Der jeweils nächste Nachbar ist so weit entfernt oder so viel lichtschwächer,
dass er höchstens 0,03 % (TIC 349376399) bzw. 1,4 % (TIC 306472525) des
gemessenen Lichts beisteuern könnte – zu wenig, um die Verdunkelung
vorzutäuschen. Ein zusätzlicher Test, bei dem geprüft wird, ob sich der
"Schwerpunkt" des Lichts auf dem Kamerabild während eines Transits leicht
verschiebt (was auf einen störenden Nachbarstern statt den Zielstern
hindeuten würde), war bei diesem schwachen Signal allerdings **nicht
aussagekräftig**: Die gemessene Verschiebung lag im Bereich dessen, was
allein durch das Bildrauschen zu erwarten ist – weder ein Hinweis auf noch
ein Ausschluss eines Fremdlicht-Ursprungs.

### Der verbleibende Schwachpunkt: die Transitdauer

Aus Umlaufperiode, Sternmasse und Sternradius lässt sich berechnen, wie lange
ein Transit höchstens dauern dürfte, wenn der Planet mittig vor dem Stern
vorbeizieht. Gemessen wird bei beiden Kandidaten eine deutlich **kürzere**
Dauer. Das lässt sich nur erklären, wenn die Bahn sehr knapp am Sternrand
vorbeiführt (ein fast "streifender" Durchgang) – geometrisch möglich, aber
von Natur aus seltener als ein mittiger Durchgang, und eine kurze, flache
Verdunkelung dieser Art kann im Prinzip auch von einem lichtschwachen
Hintergrundstern im selben Kamerapixel stammen. Das ist der Hauptgrund,
warum beide Signale trotz bestandener übriger Tests nicht als sicher gelten.

---

## Statistische Signifikanzprüfung: Ist das Signal echt oder Rauschen?

Die bisherigen Tests prüfen, ob ein **entdecktes Signal** aussieht wie ein
Doppelstern, ein Nachbarstern oder ein Instrumenten-Fehler. Sie beantworten
aber nicht die davorliegende Frage: Ist das, was die Software als "Signal"
gefunden hat, überhaupt mehr als nur eine zufällige Verdichtung von Rauschen?
Dafür wurden fünf weitere, unabhängige Tests durchgeführt (ein sechster,
der Inversionstest auf allen 50 Sternen, läuft noch und wird nachgetragen).

### Test 1: Wie viele Sterne haben überhaupt so ein "Signal"?

Wenn ein SDE-Wert von knapp 10 (die Schwelle, ab der ein Signal als
"Kandidat" gilt) bei echten Planeten selten vorkommen würde, aber bei den
hier durchsuchten 50 Sternen trotzdem häufig auftaucht, ist das ein
Warnzeichen: Dann ist ein SDE um 10 offenbar einfach das, was bei dieser
Datenqualität "normal" aus Rauschen herauskommt.

![SDE-Verteilung aller 50 Sterne](signifikanz/sde_distribution.png)

*Jeder der 50 durchsuchten Sterne liefert einen höchsten SDE-Wert – hier als
Histogramm. Die beiden Kandidaten (rote/orange Linie) liegen bei SDE 9,93
und 9,96.*

![SDE-Verteilung, Ausschnitt](signifikanz/sde_distribution_zoom.png)

**Ergebnis:** Der mittlere (Median-)SDE-Wert über alle 50 Sterne liegt bei
9,41, und 21 von 50 Sternen (42 %) erreichen von sich aus einen SDE von 9,9
oder mehr. Die beiden Kandidaten stehen also nicht am Rand einer Verteilung
auffälliger Ausreißer, sondern mitten in der breiten Masse dessen, was bei
diesen Sternen aus bloßem Rauschen zufällig herauskommt. Das ist ein klares
Warnsignal gegen die Annahme, ihr SDE allein beweise ein echtes Signal.

### Test 2: Hat die offizielle NASA/SPOC-Pipeline das Signal auch gefunden?

Die NASA-Mission TESS hat eine eigene, unabhängige automatische Software,
die jeden beobachteten Stern nach Transit-ähnlichen Signalen durchsucht und
bei einem Fund einen sogenannten TCE ("Threshold Crossing Event") meldet.
Wenn ein echter Planet vorliegt, sollte diese Pipeline ihn in der Regel
ebenfalls aufspüren.

**Ergebnis:** Für TIC 349376399 wurden alle 8 beobachteten Sektoren, für
TIC 306472525 alle 21 beobachteten Sektoren überprüft. **In keinem einzigen
Sektor hat die offizielle SPOC-Pipeline für einen der beiden Kandidaten
einen TCE gemeldet.** Das spricht gegen die Realität der Signale – allerdings
ist dieser Test nicht völlig beweiskräftig, da SPOC bei sehr flachen Signalen
(125–414 ppm, also sehr nahe an der Nachweisgrenze) auch echte, aber schwache
Planeten manchmal übersieht.

### Test 3: Findet man das Signal in beiden Daten-Hälften unabhängig wieder?

Jeder Kandidat wurde in zwei Hälften zerlegt (erste Hälfte der beobachteten
Sektoren vs. zweite Hälfte), und die Suche wurde auf jeder Hälfte komplett
unabhängig wiederholt. Ein echtes, periodisches Signal sollte in **beiden**
Hälften bei (ungefähr) derselben Periode auftauchen, auch wenn die
statistische Signifikanz wegen der halbierten Datenmenge schwächer ausfällt.

**Ergebnis:**

| Kandidat | 1. Hälfte | 2. Hälfte | Ursprüngliche Periode wiedergefunden? |
|---|---|---|---|
| TIC 349376399 (P=2,924 d) | SDE 7,41 bei P=2,467 d | SDE 6,50 bei P=0,734 d (grobe Harmonische) | **Nein, in keiner Hälfte** |
| TIC 306472525 (P=5,093 d) | SDE 7,54 bei P=1,663 d (grobe Harmonische) | SDE 8,54 bei P=7,141 d | **Nein, in keiner Hälfte** |

Bei keinem der beiden Kandidaten taucht die ursprüngliche Periode in einer
der beiden unabhängigen Hälften als stärkstes Signal wieder auf – bestenfalls
ein grober, nicht überzeugender Zusammenhang über eine "Harmonische" (ein
ganzzahliges Teilverhältnis der Periode). Das ist ein deutliches Warnzeichen:
Ein echtes Transitsignal sollte robust in Teildatensätzen wiederzufinden
sein, Rauschen dagegen nicht.

### Test 4: Würde die Software ein künstlich eingebautes Signal derselben Stärke zuverlässig finden?

Um einzuschätzen, wie empfindlich die Suche bei diesen Sternen überhaupt
ist, wurden künstliche ("synthetische") Transit-Signale mit genau der
gleichen Tiefe und Dauer wie der jeweilige Kandidat – aber bei einer anderen,
zufällig gewählten Periode – in die echten Messdaten eingefügt. Anschließend
wurde die Suche erneut durchlaufen: Wird das künstliche Signal wiedergefunden,
und mit welchem SDE?

**Ergebnis TIC 349376399:** 4 von 5 künstlich eingefügten Signalen wurden
klar wiedergefunden, mit SDE-Werten zwischen 15,0 und 18,3 (Median 15,5).
Das echte Kandidatensignal hat dagegen nur SDE 9,96 – **deutlich weniger**,
als ein echtes Signal dieser Tiefe bei diesem Stern eigentlich liefern
sollte. Das ist ein starkes Argument **gegen** die Realität dieses Signals:
Wäre es ein echter Transit derselben Tiefe, müsste es deutlich signifikanter
heraustreten.

**Ergebnis TIC 306472525:** Hier ist das Bild gemischter. Nur 1 von 5
künstlichen Signalen wurde klar wiedergefunden (SDE 15,5). Bei den anderen 4
Versuchen "gewann" in der erneuten Suche meist wieder die ursprüngliche
Kandidatenperiode (5,093 d) mit einem SDE von 9,65–9,83 – nahezu identisch
zum SDE des echten Kandidaten (9,93). Das deutet darauf hin, dass eine
Signaltiefe von nur 113 ppm bei diesem Stern ohnehin nahe an der
grundsätzlichen Nachweisgrenze liegt, unabhängig davon, ob das Signal real
ist. Dieses Ergebnis ist damit **neutraler** als bei TIC 349376399 – es
widerlegt den Kandidaten nicht, bestätigt ihn aber auch nicht.

### Test 5: Passt die gemessene Transitdauer zur bekannten Sterngröße?

![Sterndichte vs. Impact-Parameter TIC 349376399](signifikanz/density_vs_b_349376399.png)
![Sterndichte vs. Impact-Parameter TIC 306472525](signifikanz/density_vs_b_306472525.png)

Aus Periode, Transittiefe und Transitdauer lässt sich (für jeden möglichen
"Impact-Parameter" b – wie zentral oder wie seitlich der Planet vor dem
Stern vorbeizieht) berechnen, wie dicht der Stern sein müsste, damit alles
geometrisch zusammenpasst. Diese erforderliche Dichte wird mit der aus dem
TIC-Katalog bekannten, unabhängig gemessenen tatsächlichen Sterndichte
verglichen.

**Ergebnis TIC 349376399:** Bei einem mittigen Transit (b=0) müsste der
Stern **148-mal dichter** sein als katalogisiert. Erst bei einem Impact-
Parameter von b=1,002 – also praktisch exakt an der "streifenden" Grenze
(b_max=1,020, wo der Planet den Stern nur noch am äußersten Rand streift) –
passt die Geometrie zur bekannten Sterndichte. Ein derart extrem
streifender Transit ist geometrisch zwar nicht unmöglich, aber hochgradig
unwahrscheinlich und deckt sich mit dem bereits zuvor erkannten Schwachpunkt
dieses Kandidaten.

**Ergebnis TIC 306472525:** Hier ist die Situation weniger extrem. Bei b=0
wäre eine 5,4-mal zu hohe Dichte nötig, aber schon bei einem plausiblen,
deutlich weniger extremen Impact-Parameter von b=0,829 (die streifende
Grenze liegt erst bei b_max=1,011) passt die Geometrie zur tatsächlichen
Sterndichte. Ein solcher Impact-Parameter ist hoch, aber nicht unplausibel.

### Test 6: Verschwindet das Signal, wenn man die Lichtkurve umdreht?

Die Suchsoftware (TLS) sucht gezielt nach **Verdunkelungen** (Senken) in der
Lichtkurve – so sieht ein Transit aus. Spiegelt man den gesamten Lichtstrom
künstlich um (aus jeder Verdunkelung wird eine Aufhellung, und umgekehrt),
sollte ein echtes periodisches Verdunkelungs-Signal bei der ursprünglichen
Periode **verschwinden**, weil die Software dort nun nur noch eine
"Aufhellung" sieht, nach der sie gar nicht sucht. Bleibt dagegen bei genau
dieser Periode auch nach dem Umdrehen ein auffälliger Wert stehen, würde das
heißen, dass dort einfach allgemeines, richtungsunabhängiges Rauschen sitzt.

**Ergebnis:** Bei beiden Kandidaten fällt der Wert bei der jeweils
ursprünglichen Periode nach dem Umdrehen von knapp 9,9 auf **deutlich unter
0** (TIC 349376399: −0,60; TIC 306472525: −0,44) – dort ist nach der
Spiegelung also rein gar nichts Auffälliges mehr zu sehen. Das global
stärkste Signal im umgedrehten (also garantiert "falschen") Datensatz liegt
bei beiden Sternen bei SDE 8,3–9,1, allerdings bei einer ganz anderen
Periode.

**Einordnung:** Dieses Ergebnis ist in gewisser Weise erwartbar und zugleich
nur bedingt aussagekräftig. Es bestätigt, dass die gefundene Verdunkelung
bei beiden Kandidaten ein **konsistentes, bei exakt dieser Periode
wiederkehrendes Merkmal der Daten ist** und nicht einfach eine zufällige
Rauschspitze, die ebenso gut als Aufhellung hätte auftreten können – das ist
ein kleines Plus für die Realität des periodischen Musters an sich. Es
beweist aber **nicht**, dass dieses Muster von einem Planeten stammt: Auch
andere periodische, aber nicht-planetare Verdunkelungen (z. B. durch eine
Sternvariabilität oder einen verdeckten Bedeckungsveränderlichen) würden
beim Umdrehen genauso verschwinden. Dass das globale Rauschmaximum im
umgedrehten Datensatz mit SDE 8,3–9,1 ähnlich hoch bleibt wie bei vielen
anderen Sternen (siehe Test 1), bestätigt außerdem erneut, dass SDE-Werte in
dieser Größenordnung bei diesem Datensatz grundsätzlich häufig aus Rauschen
entstehen.

### Zwischenfazit der Signifikanzprüfung

Alle sechs Tests zusammen zeichnen ein **unterschiedliches Bild für beide
Kandidaten**:

- **TIC 349376399** sammelt mehrfach klar negative Evidenz: Sein SDE liegt
  mitten in der Rauschverteilung der 50 Sterne, kein TCE, die Periode taucht
  in keiner der beiden Datenhälften wieder auf, künstlich eingefügte Signale
  derselben Tiefe werden deutlich signifikanter gefunden als das echte Signal,
  und die Transitdauer passt nur bei einem praktisch streifenden Durchgang
  zur Sterngröße. Der Inversionstest zeigt zwar, dass die Verdunkelung an
  sich real und konsistent ist, sagt aber nichts über ihre Ursache aus.
  **Die Summe der Evidenz spricht deutlich gegen einen echten Planeten.**
- **TIC 306472525** zeigt dieselben Schwächen bei Test 1 (Rauschverteilung)
  und Test 3 (Split-Half), aber die Tests 4 und 5 sind deutlich weniger
  eindeutig: Die Injektionstests sind uneindeutig (die Nachweisgrenze dieses
  Sterns liegt ohnehin nahe am Kandidaten-SDE), und ein plausibler
  Impact-Parameter erklärt die Transitdauer. Auch hier bestätigt der
  Inversionstest nur, dass die Verdunkelung konsistent ist, ohne die
  eigentliche Streitfrage (Planet oder etwas anderes) zu klären.
  **Die Evidenz ist hier gemischt – weder klar bestätigend noch klar
  widerlegend.**

Ein letzter, unabhängiger Test – die Berechnung einer Fehlalarm-
Wahrscheinlichkeit (FPP) mit der Software `triceratops`, die alle
geometrisch möglichen Fehlalarm-Szenarien (Doppelstern, Hintergrundstern
etc.) gegen das Planeten-Szenario gewichtet – läuft noch und wird
nachgetragen, sobald er fertig ist.

---

## Ehrliche Einschätzung

**Keiner der 30 Kandidaten ist ein überzeugender, bestätigter Planet.** Die
große Mehrheit (28/30) trägt klare Fehlalarm-Signaturen – meist bedeckungs­
veränderliche Doppelsterne (tiefe/sehr signifikante sekundäre Eklipse, großer
Odd/Even-Unterschied) oder Signale, die durch helle Nachbarsterne im
TESS-Pixel (21″) verursacht sein könnten ("Nachbar"-Flag). Die auffällige
Häufung von Perioden um 0.65–1.5 Tage bei mehreren unabhängigen Sternen
spricht zudem für instrumentelle Restsystematik, die beim einfachen
Flatten nicht vollständig entfernt wurde – ein Hinweis, dass die hier
verwendete Pipeline für eine belastbare Planetensuche noch verfeinert
werden müsste (z. B. robusteres Detrending, Behandlung von Scattered Light).

Die zwei verbliebenen Kandidaten (TIC 349376399, TIC 306472525) bestehen zwar
alle hier implementierten automatischen Checks, aber:

- Ihr SDE liegt nur knapp über der gewählten Schwelle von 9 – im
  Periodogramm sind an vielen anderen Perioden Peaks mit SDE 6–9 zu sehen,
  d. h. die statistische Signifikanz ist moderat, nicht überwältigend.
- In den gefalteten Lichtkurven ist der Transit mit bloßem Auge kaum vom
  photometrischen Rauschen zu unterscheiden (Tiefe 125–414 ppm bei
  Streuung von mehreren 1000 ppm pro Datenpunkt) – nur die Faltung über
  viele (58–93) Transits macht das Signal überhaupt sichtbar.
- Die hier genutzten Vetting-Checks sind automatisiert und grob
  (z. B. Nachbar-Check über Gaia DR3 im VizieR-Spiegel, Transitdauer nur
  für b=0 abgeschätzt); sie schließen subtilere Fehlalarme (z. B.
  Hintergrund-Bedeckungsveränderliche außerhalb von 1′, aber innerhalb des
  TESS-Pixels von 21″) nicht aus.

**Fazit:** TIC 349376399 und TIC 306472525 sind die einzigen Signale aus
dieser Suche, die eine weitere Prüfung rechtfertigen würden. Diese
weitere, deutlich strengere Prüfung wurde inzwischen durchgeführt (siehe
[`results/vetting/bericht.md`](vetting/bericht.md)) – mit dem Ergebnis, dass
keine der klassischen Fehlalarm-Ursachen (Doppelstern, Nachbarstern,
Instrumenten-Fehler) nachgewiesen werden konnte, aber auch kein eindeutiger
Beweis für einen echten Planeten vorliegt.

Eine zusätzliche, rein statistische Signifikanzprüfung (siehe Abschnitt
"Statistische Signifikanzprüfung" oben) zeichnet nun ein differenzierteres
Bild: **TIC 349376399 ist mit hoher Wahrscheinlichkeit kein echter Planet**
– mehrere unabhängige Tests (Rauschverteilung, fehlender TCE, Split-Half-Test,
Injektionstest, Transitdauer-Geometrie) sprechen übereinstimmend dagegen.
**TIC 306472525 bleibt dagegen ein echter Grenzfall** – auch hier sprechen
die Rauschverteilung und der Split-Half-Test gegen ein eindeutig reales
Signal, aber Injektionstest und Transitdauer-Geometrie widerlegen es nicht.
Beide Kandidaten sind damit statistisch nicht gesichert und könnten erst mit
zusätzlichen, unabhängigen Beobachtungen (z. B. von einem anderen Teleskop)
wirklich bestätigt oder verworfen werden – wobei die Gesamtschau der Evidenz
für TIC 349376399 bereits deutlich in Richtung Fehlalarm/Rauschen zeigt, für
TIC 306472525 aber bislang keine Entscheidung erlaubt.

---

## Methodische Einschränkungen

- Periodensuche auf 0.5–15 Tage begrenzt (Rechenzeit); längerperiodische
  Planeten wurden nicht gesucht.
- Nur SPOC-120s-Kadenz verwendet; keine FFI/QLP-Daten.
- Flatten mit fester Fenstergröße (`window_length=401`) für alle Sterne,
  nicht individuell optimiert.
- Gaia-Nachbarsuche und VSX/SIMBAD-Abgleich liefen (wegen Wartungsarbeiten an
  CDS Straßburg) über US-Spiegelserver (`simbad.harvard.edu`,
  `vizier.cfa.harvard.edu`) sowie den VizieR-Gaia-DR3-Spiegel statt des
  ESA-Gaia-Archivs (dieses war während der Analyse nicht erreichbar).
- Transitdauer-Plausibilität wurde nur für Impact-Parameter b=0 (zentraler
  Transit) berechnet; reale Transits mit b>0 sind kürzer, daher ist der
  Check konservativ (markiert eher zu viele als zu wenige Fälle).

## Reproduzierbarkeit

Alle Skripte in `scripts/`:

1. `phase1_pi_men.py` – Validierung an Pi Men c
2. `phase2_select_stars.py` – Sternauswahl
3. `phase2_tls_search.py` – TLS-Suche (resumable/checkpointed)
4. `phase2_vetting.py` – Fehlalarm-Prüfung

Alle Zwischen- und Endergebnisse liegen als CSV/PNG in `results/`.
