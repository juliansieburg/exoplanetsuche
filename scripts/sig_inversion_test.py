"""Signifikanz Test 1: Inversionstest auf allen 50 Sternen (Runde 1).

Spiegelt den Fluss (flux -> 2 - flux), sodass aus Verdunkelungen Aufhellungen
werden. TLS sucht nur nach Verdunkelungen (Transitform), daher sollte ein
echtes Transitsignal nach der Spiegelung verschwinden. Falls trotzdem viele
Sterne ein hohes SDE liefern, zeigt das, wie oft reines Rauschen/Systematik
allein (ohne echtes Transitsignal) zufaellig ein SDE in dieser Groessenordnung
erzeugt - und damit, ob SDE~9.9 in diesem Datensatz ueberhaupt aussagekraeftig
ist.

Resumable: liest/schreibt results/signifikanz/inversion_test.csv inkrementell.
"""
import csv
import os
import warnings

import lightkurve as lk
import numpy as np
from transitleastsquares import transitleastsquares

warnings.filterwarnings("ignore")

SELECTED_CSV = "results/phase2/selected_stars.csv"
RESULTS_CSV = "results/signifikanz/inversion_test.csv"
PERIOD_MIN, PERIOD_MAX = 0.5, 15

FIELDNAMES = ["tic_id", "status", "sde_inverted", "period_inverted", "n_transits_inverted"]

with open(SELECTED_CSV) as f:
    stars = list(csv.DictReader(f))

done_ids = set()
if os.path.exists(RESULTS_CSV):
    with open(RESULTS_CSV) as f:
        for row in csv.DictReader(f):
            done_ids.add(row["tic_id"])

write_header = not os.path.exists(RESULTS_CSV)
out_f = open(RESULTS_CSV, "a", newline="")
writer = csv.DictWriter(out_f, fieldnames=FIELDNAMES)
if write_header:
    writer.writeheader()
    out_f.flush()

for star in stars:
    tic_id = star["tic_id"]
    if tic_id in done_ids:
        continue

    print(f"\n=== TIC {tic_id} (invertiert) ===", flush=True)
    row = {name: "" for name in FIELDNAMES}
    row["tic_id"] = tic_id

    try:
        search = lk.search_lightcurve(f"TIC {tic_id}", mission="TESS", author="SPOC", exptime=120)
        if len(search) == 0:
            raise RuntimeError("keine SPOC 2-min Daten gefunden")
        lc_collection = search.download_all()
        lc = lc_collection.stitch().remove_nans()
        flat_lc = lc.flatten(window_length=401)
        time = flat_lc.time.value
        flux = flat_lc.flux.value
        flux_inverted = 2.0 - flux  # Spiegelung um 1.0: Verdunkelungen <-> Aufhellungen

        model = transitleastsquares(time, flux_inverted)
        results = model.power(period_min=PERIOD_MIN, period_max=PERIOD_MAX, show_progress_bar=False)

        row.update({
            "status": "ok",
            "sde_inverted": float(results.SDE),
            "period_inverted": float(results.period),
            "n_transits_inverted": int(results.distinct_transit_count),
        })
        print(f"SDE(invertiert)={results.SDE:.2f} bei P={results.period:.4f}d", flush=True)

    except Exception as e:
        row["status"] = f"error: {e}"
        print(f"FEHLER bei TIC {tic_id}: {e}", flush=True)

    writer.writerow(row)
    out_f.flush()

out_f.close()
print("\nFertig (dieser Lauf).")
