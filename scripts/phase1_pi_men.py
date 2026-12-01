"""Phase 1: Test case. Recover the known Pi Mensae c transit in TESS data."""
import lightkurve as lk
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from transitleastsquares import transitleastsquares

TIC_ID = "TIC 261136679"
KNOWN_PERIOD = 6.2679  # days, Pi Men c (Huang et al. 2018)

print(f"Suche TESS-Lichtkurven fuer {TIC_ID} ...")
search = lk.search_lightcurve(TIC_ID, mission="TESS", author="SPOC", exptime=120)
print(search)

lc_collection = search.download_all()
lc = lc_collection.stitch().remove_nans()
flat_lc = lc.flatten(window_length=401)

time = flat_lc.time.value
flux = flat_lc.flux.value

print(f"{len(time)} Datenpunkte nach flatten.")

model = transitleastsquares(time, flux)
results = model.power(period_min=0.5, period_max=15)

print(f"Bestes Signal: Periode={results.period:.4f} d, SDE={results.SDE:.2f}")
print(f"Bekannte Periode Pi Men c: {KNOWN_PERIOD} d")
print(f"Transitanzahl: {results.distinct_transit_count}")

# Periodogramm
fig, ax = plt.subplots(figsize=(8, 5))
ax.plot(results.periods, results.power, color="black", lw=0.5)
ax.set_xlim(0.5, 15)
ax.set_xlabel("Periode [Tage]")
ax.set_ylabel("SDE")
ax.axvline(results.period, color="red", alpha=0.3, lw=3, label=f"Bestes Signal: {results.period:.3f} d")
ax.axvline(KNOWN_PERIOD, color="blue", alpha=0.5, ls="--", label=f"Pi Men c (bekannt): {KNOWN_PERIOD} d")
ax.legend()
ax.set_title(f"TLS-Periodogramm {TIC_ID}")
fig.tight_layout()
fig.savefig("results/phase1/pi_men_periodogram.png", dpi=150)
print("Periodogramm gespeichert.")

# Gefaltete Lichtkurve
fig, ax = plt.subplots(figsize=(8, 5))
ax.scatter(results.folded_phase, results.folded_y, color="gray", s=2, alpha=0.5)
ax.plot(results.model_folded_phase, results.model_folded_model, color="red", lw=2)
ax.set_xlabel("Phase")
ax.set_ylabel("Relativer Fluss")
ax.set_title(f"Gefaltete Lichtkurve {TIC_ID}, P={results.period:.4f} d")
fig.tight_layout()
fig.savefig("results/phase1/pi_men_folded.png", dpi=150)
print("Gefaltete Lichtkurve gespeichert.")

if abs(results.period - KNOWN_PERIOD) < 0.01 or abs(results.period * 2 - KNOWN_PERIOD) < 0.01:
    print("ERFOLG: Bekannter Planet Pi Men c wiedergefunden.")
else:
    print("WARNUNG: Periode stimmt nicht mit Pi Men c ueberein, pruefen.")
