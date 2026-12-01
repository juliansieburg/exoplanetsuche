"""Signifikanz Test 4: Injection-Recovery-Test.

Injiziert ein kuenstliches Transitsignal (gleiche Tiefe/Dauer wie der echte
Kandidat, aber andere Periode/Phase) in die echte, flache Lichtkurve und
prueft, mit welchem SDE die gleiche TLS-Pipeline dieses *bekannte* Signal
wiederfindet. Das zeigt, welches SDE ein echtes Signal dieser Tiefe in
diesen Daten erwartungsgemaess erzeugt - zum Vergleich mit dem SDE des
tatsaechlichen Kandidatensignals.
"""
import json
import warnings

import lightkurve as lk
import numpy as np
from transitleastsquares import transitleastsquares

warnings.filterwarnings("ignore")

GOLDEN = 1.6180339887

CANDIDATES = {
    "349376399": {"period": 2.9237507529150246, "t0": 3666.686528674148,
                  "duration": 0.03173416477841009, "depth": 419e-6},
    "306472525": {"period": 5.093195695463917, "t0": 2037.3098139536673,
                  "duration": 0.04593110880287879, "depth": 113e-6},
}
PERIOD_MIN, PERIOD_MAX = 0.5, 15
N_INJECTIONS = 5  # mehrere Phasen/Perioden pro Kandidat fuer Robustheit
OUT_JSON = "results/signifikanz/injection_recovery.json"


def trapezoid_transit(phase, half_dur_phase, depth):
    """Einfaches Trapez-Transitprofil: voller Boden, lineare Flanken."""
    ingress = half_dur_phase * 0.2
    x = np.abs(phase)
    shape = np.zeros_like(x)
    flat = x <= (half_dur_phase - ingress)
    ramp = (x > (half_dur_phase - ingress)) & (x <= half_dur_phase)
    shape[flat] = 1.0
    shape[ramp] = (half_dur_phase - x[ramp]) / ingress
    return 1.0 - depth * shape


summary = {}

for tic_id, p in CANDIDATES.items():
    print(f"\n=== TIC {tic_id} ===", flush=True)
    search = lk.search_lightcurve(f"TIC {tic_id}", mission="TESS", author="SPOC", exptime=120)
    lc_collection = search.download_all()
    lc = lc_collection.stitch().remove_nans()
    flat = lc.flatten(window_length=401)
    time = flat.time.value
    flux_real = flat.flux.value

    period, duration, depth = p["period"], p["duration"], p["depth"]
    half_dur_phase = (duration / period) / 2

    results_list = []
    rng = np.random.default_rng(7)
    for k in range(N_INJECTIONS):
        period_inj = period * GOLDEN * (1 + 0.05 * (k - N_INJECTIONS // 2))
        period_inj = min(max(period_inj, PERIOD_MIN + 0.5), PERIOD_MAX - 0.5)
        t0_inj = time.min() + rng.uniform(0, period_inj)

        phase_inj = (time - t0_inj) / period_inj - np.round((time - t0_inj) / period_inj)
        inj_shape = trapezoid_transit(phase_inj, half_dur_phase, depth)
        flux_injected = flux_real * inj_shape

        model = transitleastsquares(time, flux_injected)
        res = model.power(period_min=PERIOD_MIN, period_max=PERIOD_MAX, show_progress_bar=False)

        recovered = abs(res.period - period_inj) < 0.02 * period_inj or any(
            abs(res.period / period_inj - m) < 0.01 for m in (0.5, 1, 2, 3)
        )
        print(f"  Injektion {k+1}/{N_INJECTIONS}: P_inj={period_inj:.4f}d -> "
              f"SDE={res.SDE:.2f}, P_gefunden={res.period:.4f}d "
              f"-> {'WIEDERGEFUNDEN' if recovered else 'NICHT wiedergefunden'}", flush=True)

        results_list.append({
            "period_injected": period_inj, "sde_recovered": float(res.SDE),
            "period_found": float(res.period), "recovered": bool(recovered),
        })

    sdes = [r["sde_recovered"] for r in results_list]
    n_recovered = sum(r["recovered"] for r in results_list)
    summary[tic_id] = {
        "injections": results_list,
        "n_recovered": n_recovered,
        "n_total": N_INJECTIONS,
        "median_sde_injected": float(np.median(sdes)),
        "depth_used": depth, "duration_used": duration,
    }
    print(f"  -> {n_recovered}/{N_INJECTIONS} wiedergefunden, Median-SDE={np.median(sdes):.2f}", flush=True)

with open(OUT_JSON, "w") as f:
    json.dump(summary, f, indent=2)

print(f"\nGespeichert: {OUT_JSON}")
