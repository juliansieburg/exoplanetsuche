"""Signifikanz Test 6: Transitmodell mit freiem Impact-Parameter b,
Vergleich der daraus folgenden Sterndichte mit der TIC-Sterndichte.

Nutzt die analytische Beziehung (Seager & Mallen-Ornelas 2003) zwischen
Transitdauer T14, Periode P, Tiefe (-> Rp/Rstar=k) und Impact-Parameter b:

    a/Rstar(b) = (P / (pi * T14)) * sqrt((1+k)^2 - b^2)

Daraus folgt ueber Keplers ddrittes Gesetz die Sterndichte, die noetig waere,
damit Periode+Tiefe+Dauer zusammenpassen - als Funktion von b. Wird diese
mit der tatsaechlichen (TIC-Photometrie-basierten) Sterndichte verglichen,
zeigt sich, ob ein physikalisch plausibler Impact-Parameter (0 <= b < 1+k)
existiert, der die kurze gemessene Dauer erklaeren kann.
"""
import json
import warnings

import matplotlib
import numpy as np
from astropy import constants as const
from astroquery.mast import Catalogs

matplotlib.use("Agg")
import matplotlib.pyplot as plt

warnings.filterwarnings("ignore")

G = const.G.cgs.value
MSUN = const.M_sun.cgs.value
RSUN = const.R_sun.cgs.value
DAY = 86400.0

CANDIDATES = {
    "349376399": {"period": 2.9237507529150246, "duration": 0.03173416477841009, "depth": 419e-6},
    "306472525": {"period": 5.093195695463917, "duration": 0.04593110880287879, "depth": 113e-6},
}
OUT_DIR = "results/signifikanz"
summary = {}

for tic_id, p in CANDIDATES.items():
    print(f"\n=== TIC {tic_id} ===")
    period_s = p["period"] * DAY
    t14_s = p["duration"] * DAY
    k = np.sqrt(p["depth"])

    tic_info = Catalogs.query_criteria(catalog="Tic", ID=tic_id)
    rstar = float(tic_info["rad"][0]) * RSUN
    rstar_err = float(tic_info["e_rad"][0]) * RSUN
    mstar = float(tic_info["mass"][0]) * MSUN
    mstar_err = float(tic_info["e_mass"][0]) * MSUN
    rho_tic = mstar / (4 / 3 * np.pi * rstar**3)
    # einfache Fehlerfortpflanzung
    rho_tic_err = rho_tic * np.sqrt((mstar_err / mstar) ** 2 + (3 * rstar_err / rstar) ** 2)
    print(f"  TIC-Sterndichte: {rho_tic:.3f} +- {rho_tic_err:.3f} g/cm^3 "
          f"(M={mstar/MSUN:.3f} Msun, R={rstar/RSUN:.3f} Rsun)")

    b_max = 1 + k  # grazing limit
    b_grid = np.linspace(0, b_max * 0.999, 2000)
    arg = (1 + k) ** 2 - b_grid**2
    valid = arg >= 0
    a_over_rstar = np.full_like(b_grid, np.nan)
    a_over_rstar[valid] = (period_s / (np.pi * t14_s)) * np.sqrt(arg[valid])
    rho_of_b = (3 * np.pi / (G * period_s**2)) * a_over_rstar**3

    # b bei dem rho_of_b == rho_tic
    diffs = rho_of_b - rho_tic
    sign_changes = np.where(np.diff(np.sign(diffs[valid])) != 0)[0]
    b_valid = b_grid[valid]
    b_match = float(b_valid[sign_changes[0]]) if len(sign_changes) else None

    rho_at_b0 = rho_of_b[0]
    print(f"  Bei b=0 (zentraler Transit) erforderliche Sterndichte: {rho_at_b0:.3f} g/cm^3 "
          f"({rho_at_b0/rho_tic:.2f}x TIC-Wert)")
    if b_match is not None:
        print(f"  Sterndichte passt zur TIC-Dichte bei b = {b_match:.3f} "
              f"(grazing-Grenze ist b_max={b_max:.3f})")
        explains_duration = b_match < 0.95 * b_max
    else:
        print("  Keine Loesung gefunden: Selbst bei fast grasendem Transit (b->b_max) "
              "wird die TIC-Sterndichte nicht erreicht!")
        explains_duration = False

    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(b_valid, rho_of_b[valid], color="black", label="aus Dauer/Tiefe/Periode erforderliche Dichte")
    ax.axhline(rho_tic, color="red", label=f"TIC-Sterndichte ({rho_tic:.3f} g/cm³)")
    ax.fill_between(b_valid, rho_tic - rho_tic_err, rho_tic + rho_tic_err, color="red", alpha=0.15)
    if b_match is not None:
        ax.axvline(b_match, color="blue", ls="--", label=f"Uebereinstimmung bei b={b_match:.3f}")
    ax.axvline(b_max, color="gray", ls=":", label=f"grasende Grenze b_max={b_max:.3f}")
    ax.set_xlabel("Impact-Parameter b")
    ax.set_ylabel("Sterndichte [g/cm³]")
    ax.set_yscale("log")
    ax.set_title(f"TIC {tic_id}: erforderliche vs. tatsaechliche Sterndichte")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(f"{OUT_DIR}/density_vs_b_{tic_id}.png", dpi=150)
    plt.close(fig)

    summary[tic_id] = {
        "rho_tic_gcm3": rho_tic, "rho_tic_err_gcm3": rho_tic_err,
        "rho_required_b0_gcm3": float(rho_at_b0),
        "ratio_b0_to_tic": float(rho_at_b0 / rho_tic),
        "b_match": b_match, "b_max_grazing": float(b_max),
        "explains_duration_with_plausible_b": explains_duration,
    }

def _json_default(o):
    if isinstance(o, np.bool_):
        return bool(o)
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.floating):
        return float(o)
    raise TypeError(f"Object of type {o.__class__.__name__} is not JSON serializable")


with open(f"{OUT_DIR}/density_fit.json", "w") as f:
    json.dump(summary, f, indent=2, default=_json_default)

print(f"\nGespeichert: {OUT_DIR}/density_fit.json")
