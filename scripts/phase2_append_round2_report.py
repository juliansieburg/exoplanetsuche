"""Schreibt die Ergebnisse von Runde 2 (neue 50 Sterne) als neuen Abschnitt
in results/bericht.md, in einfacher Sprache, nach demselben Muster wie
Runde 1.
"""
import csv

TLS_CSV = "results/phase2/tls_results_round2.csv"
VETTING_CSV = "results/phase2/vetting_results_round2.csv"
BERICHT = "results/bericht.md"

with open(TLS_CSV) as f:
    tls_rows = list(csv.DictReader(f))

ok_rows = [r for r in tls_rows if r["status"] == "ok"]
candidates = [r for r in tls_rows if r.get("passes_filter") == "True"]

with open(VETTING_CSV) as f:
    vetting_rows = list(csv.DictReader(f))

passed = [r for r in vetting_rows if r["verdict"] == "besteht alle automatischen Checks"]
failed = [r for r in vetting_rows if r["verdict"] != "besteht alle automatischen Checks"]

lines = []
lines.append("\n---\n")
lines.append("\n## Runde 2: Eine zweite, unabhängige Stichprobe von 50 Sternen\n")
lines.append(
    "\nUm zu prüfen, ob die erste Suche (50 Sterne, siehe oben) ein "
    "Zufallsergebnis war oder sich wiederholt, wurde dieselbe Methode noch "
    "einmal auf eine **zweite, komplett neue Stichprobe von 50 Sternen** "
    "angewendet (andere TESS-Ziele, gleiche Auswahlkriterien: Tmag 9–12, "
    "mindestens 3 beobachtete Sektoren, nicht bereits in der offiziellen "
    "TOI-Liste). Pipeline und Schwellenwerte (SDE>9, mindestens 3 Transits) "
    "sind identisch zu Runde 1.\n"
)
lines.append(
    f"\n**Ergebnis der TLS-Suche:** Von {len(ok_rows)} erfolgreich "
    f"durchsuchten Sternen erreichten {len(candidates)} die "
    "Mindestschwelle (SDE>9, ≥3 Transits) und wurden an die Vetting-Checks "
    "weitergereicht.\n"
)

if passed:
    lines.append(
        f"\n**Ergebnis des Vetting:** {len(passed)} von {len(vetting_rows)} "
        "Kandidaten bestehen alle automatischen Fehlalarm-Checks "
        "(Katalog-Abgleich, Odd/Even, Sekundäreklipse, Nachbarsterne, "
        "Transitdauer-Plausibilität) und sind damit – nach demselben "
        "Maßstab wie in Runde 1 – vorläufige, ungeprüfte Kandidaten:\n"
    )
    lines.append("\n| TIC ID | Periode [d] | SDE | Transits | Tiefe [ppm] |\n")
    lines.append("|---|---|---|---|---|\n")
    for r in passed:
        lines.append(
            f"| {r['tic_id']} | {float(r['period']):.4f} | {float(r['sde']):.2f} "
            f"| {r['n_transits']} | {float(r['depth'])*1e6:.0f} |\n"
        )
    lines.append(
        "\nDiese Kandidaten wurden bislang **nur** mit den automatischen "
        "Checks aus Phase 2 geprüft, nicht mit der tieferen, unabhängigen "
        "Prüfung oder den statistischen Signifikanztests, die für die "
        "Kandidaten aus Runde 1 (TIC 349376399, TIC 306472525) "
        "durchgeführt wurden. Angesichts der Erfahrung aus Runde 1 – dort "
        "bestanden zunächst 2 von 30 Kandidaten die automatischen Checks, "
        "aber die anschließende, strengere Prüfung ergab, dass mindestens "
        "einer davon mit hoher Wahrscheinlichkeit kein echter Planet ist – "
        "sollten auch diese neuen Kandidaten als **unsicher** gelten, bis "
        "sie ebenso gründlich geprüft wurden.\n"
    )
else:
    lines.append(
        "\n**Ergebnis des Vetting:** Keiner der "
        f"{len(vetting_rows)} Kandidaten, die die TLS-Schwelle erreicht "
        "haben, besteht alle automatischen Fehlalarm-Checks. Alle zeigen "
        "mindestens eines der bekannten Fehlalarm-Merkmale (z. B. "
        "Odd/Even-Unterschied, Sekundäreklipse, heller Nachbarstern, "
        "unplausible Transitdauer, oder bereits bekannt in Katalogen). "
        "**Aus dieser zweiten Stichprobe ergibt sich damit kein neuer "
        "Planetenkandidat.**\n"
    )

lines.append(
    "\nDieses Ergebnis passt zur bereits in Runde 1 geäußerten Einschätzung: "
    "Bei der hier verwendeten, bewusst einfachen Pipeline (festes Flatten-"
    "Fenster, automatisierte Schwellenwerte) ist die Rate an Fehlalarmen "
    "hoch, und ein SDE knapp über 9 reicht allein nicht aus, um einen "
    "Kandidaten als echten Planeten zu werten.\n"
)

with open(BERICHT, "a") as f:
    f.writelines(lines)

print(f"Runde 2 Abschnitt an {BERICHT} angehaengt.")
print(f"{len(candidates)} Kandidaten aus TLS, {len(passed)} bestehen alle Checks.")
