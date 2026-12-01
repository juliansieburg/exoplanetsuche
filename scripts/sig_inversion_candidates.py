"""Signifikanz Test 1 (fokussiert): Inversionstest nur auf den zwei Kandidaten.

Spiegelt den Fluss (flux -> 2 - flux), sodass aus Verdunkelungen Aufhellungen
werden. TLS sucht nur nach Verdunkelungen (Transitform). Ein echtes Transit-
signal sollte nach der Spiegelung bei der ursprünglichen Periode verschwinden
oder stark abschwächen. Bleibt der SDE bei genau dieser Periode ähnlich hoch,
deutet das auf ein symmetrisches (Rauschen/Systematik-)Signal statt auf einen
echten, asymmetrisch verdunkelnden Transit hin.

Im Gegensatz zum ursprünglichen Plan (Inversionstest auf allen 50 Sternen)
beschränkt sich dieser Test auf die zwei verbliebenen Kandidaten selbst, da
die Frage "wie oft liefert reines Rauschen bei diesen 50 Sternen ein SDE um
9.9" bereits durch die SDE-Verteilung (Test 1 des Signifikanz-Berichts)
beantwortet ist. Hier geht es um die direktere Frage: verschwindet das
jeweils eigene Signal beim Invertieren?
"""
import json
import warnings

import lightkurve as lk
import numpy as np
from transitleastsquares import transitleastsquares

warnings.filterwarnings("ignore")

CANDIDATES = {
    "349376399": {"period": 2.9237507529150246, "sde_original": 9.96015984596216},
    "306472525": {"period": 5.093195695463917, "sde_original": 9.925464027387473},
}
PERIOD_MIN, PERIOD_MAX = 0.5, 15
OUT_JSON = "results/signifikanz/inversion_test_candidates.json"

summary = {}

for tic_id, info in CANDIDATES.items():
    print(f"\n=== TIC {tic_id} (invertiert) ===", flush=True)
    period_orig = info["period"]

    search = lk.search_lightcurve(f"TIC {tic_id}", mission="TESS", author="SPOC", exptime=120)
    lc_collection = search.download_all()
    lc = lc_collection.stitch().remove_nans()
    flat_lc = lc.flatten(window_length=401)
    time = flat_lc.time.value
    flux = flat_lc.flux.value
    flux_inverted = 2.0 - flux  # Spiegelung um 1.0: Verdunkelungen <-> Aufhellungen

    model = transitleastsquares(time, flux_inverted)
    results = model.power(period_min=PERIOD_MIN, period_max=PERIOD_MAX, show_progress_bar=False)

    # SDE bei der urspruenglichen Periode im invertierten Periodogramm
    # (nicht nur das globale Maximum, sondern gezielt an P_original)
    periods = np.asarray(results.periods)
    power = np.asarray(results.power)
    idx_at_orig = int(np.argmin(np.abs(periods - period_orig)))
    sde_at_orig_period = float(power[idx_at_orig])

    print(f"  Global stärkstes invertiertes Signal: SDE={results.SDE:.2f} bei P={results.period:.4f}d", flush=True)
    print(f"  Invertiertes Signal bei der Original-Periode ({period_orig:.4f}d): "
          f"SDE~{sde_at_orig_period:.2f}", flush=True)

    summary[tic_id] = {
        "period_original": period_orig,
        "sde_original": info["sde_original"],
        "sde_inverted_global_max": float(results.SDE),
        "period_inverted_global_max": float(results.period),
        "sde_inverted_at_original_period": sde_at_orig_period,
        "signal_disappears_when_inverted": bool(sde_at_orig_period < 7.0),
    }

with open(OUT_JSON, "w") as f:
    json.dump(summary, f, indent=2)

print(f"\nGespeichert: {OUT_JSON}")
