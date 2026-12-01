"""Phase 2b Runde 2: TLS-Suche fuer die 50 neuen Sterne aus Runde 2.

Identisch zu phase2_tls_search.py, nur mit anderen Ein-/Ausgabepfaden.
Resumable: liest/schreibt results/phase2/tls_results_round2.csv inkrementell.
"""
import csv
import os
import warnings

import lightkurve as lk
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from transitleastsquares import transitleastsquares

warnings.filterwarnings("ignore")

SELECTED_CSV = "results/phase2/selected_stars_round2.csv"
RESULTS_CSV = "results/phase2/tls_results_round2.csv"
PLOTS_DIR = "results/phase2/plots_round2"
PERIOD_MIN, PERIOD_MAX = 0.5, 15
SDE_THRESHOLD = 9
MIN_TRANSITS = 3

FIELDNAMES = [
    "tic_id", "status", "n_points", "period", "t0", "duration", "depth",
    "sde", "n_transits", "odd_even_mismatch", "secondary_eclipse_sigma",
    "passes_filter",
]

os.makedirs(PLOTS_DIR, exist_ok=True)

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


def secondary_eclipse_significance(phase, flux, transit_duration_phase):
    """Vergleicht Fluss um Phase 0.5 mit Streuung ausserhalb der Transits."""
    half_win = max(transit_duration_phase / 2, 0.01)
    in_secondary = (np.abs(phase - 0.5) < half_win)
    out_of_transit = (np.abs(phase) > 2 * half_win) & (np.abs(phase - 0.5) > 2 * half_win)
    if in_secondary.sum() < 5 or out_of_transit.sum() < 20:
        return 0.0
    oot_std = np.std(flux[out_of_transit])
    oot_mean = np.mean(flux[out_of_transit])
    sec_mean = np.mean(flux[in_secondary])
    sec_err = oot_std / np.sqrt(in_secondary.sum())
    if sec_err == 0:
        return 0.0
    return (oot_mean - sec_mean) / sec_err


for star in stars:
    tic_id = star["tic_id"]
    if tic_id in done_ids:
        continue

    print(f"\n=== TIC {tic_id} (Tmag={star['tmag']}, {star['n_sectors']} Sektoren) ===", flush=True)
    row = {name: "" for name in FIELDNAMES}
    row["tic_id"] = tic_id

    try:
        search = lk.search_lightcurve(
            f"TIC {tic_id}", mission="TESS", author="SPOC", exptime=120
        )
        if len(search) == 0:
            raise RuntimeError("keine SPOC 2-min Daten gefunden")
        lc_collection = search.download_all()
        lc = lc_collection.stitch().remove_nans()
        flat_lc = lc.flatten(window_length=401)
        time = flat_lc.time.value
        flux = flat_lc.flux.value
        row["n_points"] = len(time)
        print(f"{len(time)} Datenpunkte.", flush=True)

        model = transitleastsquares(time, flux)
        results = model.power(period_min=PERIOD_MIN, period_max=PERIOD_MAX, show_progress_bar=False)

        sde = float(results.SDE)
        n_transits = int(results.distinct_transit_count)
        period = float(results.period)
        duration = float(results.duration)
        depth = float(1 - results.depth)

        transit_duration_phase = duration / period
        sec_sigma = secondary_eclipse_significance(
            np.asarray(results.folded_phase), np.asarray(results.folded_y), transit_duration_phase
        )

        row.update({
            "status": "ok",
            "period": period,
            "t0": float(results.T0),
            "duration": duration,
            "depth": depth,
            "sde": sde,
            "n_transits": n_transits,
            "odd_even_mismatch": float(results.odd_even_mismatch),
            "secondary_eclipse_sigma": sec_sigma,
        })

        passes = sde > SDE_THRESHOLD and n_transits >= MIN_TRANSITS
        row["passes_filter"] = passes

        print(
            f"Periode={period:.4f}d SDE={sde:.2f} Transits={n_transits} "
            f"OddEven={results.odd_even_mismatch:.2f} Sek.Eklipse_sigma={sec_sigma:.2f} "
            f"-> {'KANDIDAT' if passes else 'verworfen'}",
            flush=True,
        )

        if passes:
            fig, axes = plt.subplots(1, 2, figsize=(12, 5))
            axes[0].plot(results.periods, results.power, color="black", lw=0.5)
            axes[0].axvline(period, color="red", alpha=0.3, lw=3)
            axes[0].set_xlabel("Periode [Tage]")
            axes[0].set_ylabel("SDE")
            axes[0].set_title(f"TIC {tic_id}: Periodogramm")

            axes[1].scatter(results.folded_phase, results.folded_y, color="gray", s=2, alpha=0.5)
            axes[1].plot(results.model_folded_phase, results.model_folded_model, color="red", lw=2)
            axes[1].set_xlabel("Phase")
            axes[1].set_ylabel("Relativer Fluss")
            axes[1].set_title(f"Gefaltet, P={period:.4f} d")
            fig.tight_layout()
            fig.savefig(f"{PLOTS_DIR}/tic_{tic_id}.png", dpi=150)
            plt.close(fig)

    except Exception as e:
        row["status"] = f"error: {e}"
        row["passes_filter"] = False
        print(f"FEHLER bei TIC {tic_id}: {e}", flush=True)

    writer.writerow(row)
    out_f.flush()

out_f.close()
print("\nFertig (dieser Lauf).")
