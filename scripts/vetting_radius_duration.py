"""Vetting Schritt 4: Planetenradius aus Tiefe + TIC-Radius, erwartete vs. gemessene Transitdauer.

Fehlerfortpflanzung per Monte-Carlo (10000 Samples) unter Beruecksichtigung
der Unsicherheiten in Tiefe, Sternradius und Sternmasse.
"""
import json
import warnings

import numpy as np
from astroquery.mast import Catalogs

warnings.filterwarnings("ignore")

RSUN_TO_REARTH = 109.2
AU_TO_RSUN = 215.032
N_MC = 200_000
RNG = np.random.default_rng(42)

CANDIDATES = {
    "349376399": {
        "period": 2.9237507529150246, "period_err": 0.0005,
        "duration": 0.03173416477841009,  # Tage (von TLS)
        "depth": 419e-6, "depth_err": 100e-6,  # gewichtete Einzeltransit-Tiefe +- aus Schritt 2
    },
    "306472525": {
        "period": 5.093195695463917, "period_err": 0.0005,
        "duration": 0.04593110880287879,
        "depth": 113e-6, "depth_err": 29e-6,
    },
}

OUT_JSON = "results/vetting/radius_duration_summary.json"

summary = {}

for tic_id, p in CANDIDATES.items():
    print(f"\n=== TIC {tic_id} ===")
    tic_info = Catalogs.query_criteria(catalog="Tic", ID=tic_id)
    rstar = float(tic_info["rad"][0])
    rstar_err = float(tic_info["e_rad"][0])
    mstar = float(tic_info["mass"][0])
    mstar_err = float(tic_info["e_mass"][0])
    print(f"  Rstar = {rstar:.3f} +- {rstar_err:.3f} Rsun, Mstar = {mstar:.3f} +- {mstar_err:.3f} Msun")

    depth_s = RNG.normal(p["depth"], p["depth_err"], N_MC)
    depth_s = np.clip(depth_s, 1e-8, None)
    rstar_s = RNG.normal(rstar, rstar_err, N_MC)
    mstar_s = RNG.normal(max(mstar, 1e-3), mstar_err, N_MC)
    period_s = RNG.normal(p["period"], p["period_err"], N_MC)

    rp_rsun = np.sqrt(depth_s) * rstar_s
    rp_rearth = rp_rsun * RSUN_TO_REARTH

    period_yr = period_s / 365.25
    a_au = (mstar_s * period_yr**2) ** (1 / 3)
    a_rsun = a_au * AU_TO_RSUN
    t14_max_days = (period_s / np.pi) * (rstar_s / a_rsun)  # b=0, Rp<<Rstar

    rp_med, rp_lo, rp_hi = np.percentile(rp_rearth, [50, 16, 84])
    t14_med, t14_lo, t14_hi = np.percentile(t14_max_days, [50, 16, 84])

    measured_dur = p["duration"]
    # Wie viele Sigma liegt die gemessene Dauer ueber der max. erwarteten (b=0) Dauer?
    t14_std = (t14_hi - t14_lo) / 2
    sigma_excess = (measured_dur - t14_med) / t14_std if t14_std > 0 else np.nan
    # Impliziter Impact-Parameter, falls measured_dur <= t14_med (sonst nicht definiert/grazing-verdaechtig)
    ratio = measured_dur / t14_med
    b_implied = np.sqrt(max(0.0, 1 - ratio**2)) if ratio <= 1 else None

    print(f"  Rp = {rp_med:.3f} (+{rp_hi-rp_med:.3f}/-{rp_med-rp_lo:.3f}) R_Erde")
    print(f"  Erwartete max. Transitdauer (b=0): {t14_med*24:.3f} (+{( t14_hi-t14_med)*24:.3f}/"
          f"-{(t14_med-t14_lo)*24:.3f}) h")
    print(f"  Gemessene Transitdauer: {measured_dur*24:.3f} h")
    print(f"  Verhaeltnis gemessen/erwartet(b=0) = {ratio:.3f}"
          + (f" -> impliziter b = {b_implied:.2f}" if b_implied is not None else " -> LAENGER als b=0-Maximum!"))

    plausible = ratio <= 1.5  # grosszuegige Toleranz fuer Unsicherheiten

    summary[tic_id] = {
        "rstar_rsun": rstar, "rstar_err_rsun": rstar_err,
        "mstar_msun": mstar, "mstar_err_msun": mstar_err,
        "rp_rearth_median": float(rp_med), "rp_rearth_16": float(rp_lo), "rp_rearth_84": float(rp_hi),
        "expected_max_duration_h_median": float(t14_med * 24),
        "expected_max_duration_h_16": float(t14_lo * 24), "expected_max_duration_h_84": float(t14_hi * 24),
        "measured_duration_h": measured_dur * 24,
        "duration_ratio_measured_over_expected": float(ratio),
        "implied_impact_parameter": float(b_implied) if b_implied is not None else None,
        "duration_plausible": bool(plausible),
    }

with open(OUT_JSON, "w") as f:
    json.dump(summary, f, indent=2)

print(f"\nGespeichert: {OUT_JSON}")
