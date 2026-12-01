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

**Update nach vertiefter, unabhängiger Nachprüfung** (siehe
[`results/vetting/bericht.md`](vetting/bericht.md) für alle Details,
Plots und Zahlen): Für beide Kandidaten wurden danach noch deutlich
strengere Tests gemacht – unter der Annahme "erstmal Fehlalarm, bis das
Gegenteil bewiesen ist". Kurz zusammengefasst:

- Beide Sterne stehen in keinem einzigen bekannten Katalog (kein TOI, keine
  bekannte Doppelsternklassifizierung in SIMBAD, kein Treffer in der
  Variablensternliste VSX, kein Treffer im TESS-Doppelstern-Katalog).
- Die Tiefe bleibt gleich, egal ob man mit einer größeren oder kleineren
  Foto­metrie-Apertur misst oder die Glättung der Lichtkurve verändert – ein
  einzelner, schwacher Messfehler der Pipeline ist damit unwahrscheinlich.
- Die geraden und ungeraden Transits sind gleich tief, es gibt keine zweite
  Verdunkelung auf der gegenüberliegenden Bahnseite – beides spricht gegen
  einen Doppelstern als Erklärung.
- Ein echter Schwachpunkt bleibt: Aus Periode, Sternmasse und -radius
  errechnet sich eine deutlich längere Transitdauer, als tatsächlich
  gemessen wird. Das lässt sich nur erklären, wenn die Bahn sehr knapp am
  Sternrand vorbeiführt (fast "streifend") – geometrisch möglich, aber von
  Natur aus unwahrscheinlicher als ein zentraler Durchgang, und so eine
  kurze, flache Verdunkelung kann auch durch einen schwachen Hintergrundstern
  entstehen, der zufällig im selben Bildpunkt liegt.
- Die Signale sind so schwach, dass man einen einzelnen Transit mit bloßem
  Auge nicht erkennen kann – erst die Kombination vieler Transits macht das
  Signal sichtbar. Ein Test, ob das Dimmen wirklich vom Zielstern und nicht
  von einem Nachbarpixel kommt (Zentroid-Verschiebung), war bei diesem
  schwachen Signal nicht aussagekräftig: Das gemessene "Wackeln" der
  Lichtquelle lag im Bereich dessen, was man allein durch Bildrauschen
  erwarten würde.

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
Beweis für einen echten Planeten vorliegt. Beide bleiben damit unsichere,
aber nicht widerlegte Kandidaten, die erst mit zusätzlichen, unabhängigen
Beobachtungen (z. B. von einem anderen Teleskop) wirklich bestätigt oder
verworfen werden könnten.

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
