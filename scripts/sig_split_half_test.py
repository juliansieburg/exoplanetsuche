"""Signifikanz Test 3: Split-Half-Test.

Teilt die Sektoren jedes Kandidaten chronologisch in zwei Haelften und sucht
in jeder Haelfte unabhaengig mit TLS nach der Periode. Taucht dieselbe
Periode (innerhalb einer Toleranz) in beiden Haelften unabhaengig auf, ist
das ein starkes Argument fuer ein reales, durchgaengiges Signal.
"""
import json
import warnings

import lightkurve as lk
import numpy as np
from transitleastsquares import transitleastsquares

warnings.filterwarnings("ignore")

CANDIDATES = {
    "349376399": {"period": 2.9237507529150246, "period_tol": 0.02},
    "306472525": {"period": 5.093195695463917, "period_tol": 0.02},
}
PERIOD_MIN, PERIOD_MAX = 0.5, 15
OUT_JSON = "results/signifikanz/split_half_test.json"

summary = {}

for tic_id, p in CANDIDATES.items():
    print(f"\n=== TIC {tic_id} ===", flush=True)
    search = lk.search_lightcurve(f"TIC {tic_id}", mission="TESS", author="SPOC", exptime=120)
    lc_collection = search.download_all()

    sectors_sorted = sorted(lc_collection, key=lambda lc: lc.meta.get("SECTOR", 0))
    n = len(sectors_sorted)
    half1 = sectors_sorted[: n // 2]
    half2 = sectors_sorted[n // 2:]
    sectors1 = [lc.meta.get("SECTOR") for lc in half1]
    sectors2 = [lc.meta.get("SECTOR") for lc in half2]
    print(f"  Haelfte 1 ({len(half1)} Sektoren): {sectors1}", flush=True)
    print(f"  Haelfte 2 ({len(half2)} Sektoren): {sectors2}", flush=True)

    half_results = {}
    for label, half in [("half1", half1), ("half2", half2)]:
        lc = lk.LightCurveCollection(half).stitch().remove_nans()
        flat = lc.flatten(window_length=401)
        time = flat.time.value
        flux = flat.flux.value

        model = transitleastsquares(time, flux)
        results = model.power(period_min=PERIOD_MIN, period_max=PERIOD_MAX, show_progress_bar=False)

        period_match = abs(results.period - p["period"]) < p["period_tol"]
        # Pruefe auch ganzzahlige Vielfache/Teiler (TLS findet manchmal Harmonische)
        ratio = results.period / p["period"]
        harmonic_match = any(abs(ratio - k) < 0.01 or abs(ratio - 1 / k) < 0.01 for k in range(1, 5))

        half_results[label] = {
            "sectors": [int(s) for s in (sectors1 if label == "half1" else sectors2)],
            "sde": float(results.SDE),
            "period": float(results.period),
            "n_transits": int(results.distinct_transit_count),
            "matches_original_period": bool(period_match),
            "matches_harmonic": bool(harmonic_match),
        }
        print(f"    {label}: SDE={results.SDE:.2f}, P={results.period:.4f}d "
              f"(Original: {p['period']:.4f}d) -> "
              f"{'TREFFER' if period_match else ('Harmonische' if harmonic_match else 'kein Treffer')}",
              flush=True)

    summary[tic_id] = half_results

with open(OUT_JSON, "w") as f:
    json.dump(summary, f, indent=2)

print(f"\nGespeichert: {OUT_JSON}")
