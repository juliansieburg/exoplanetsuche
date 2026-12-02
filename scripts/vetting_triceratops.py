"""Vetting Schritt 7: Fehlalarm-Wahrscheinlichkeit (FPP) mit triceratops.

Da das ESA-Gaia-Archiv (gea.esac.esa.int) zum Zeitpunkt der Analyse wegen
Wartungsarbeiten nicht erreichbar war, wird triceratops' eigene
Gaia-Hintergrundsternpopulations-Abfrage durch eine Version ersetzt, die
denselben Algorithmus verwendet, aber ueber den VizieR-Gaia-DR3-Spiegel
(Harvard) abfragt. Ebenso wird der VizieR-Server global auf den
Harvard-Spiegel umgestellt, da der CDS-Strasbourg-Spiegel ebenfalls down ist.
"""
import json
import sys
import warnings

import lightkurve as lk
import numpy as np

warnings.filterwarnings("ignore")

VIZIER_SERVER = "vizier.cfa.harvard.edu"

# --- Monkeypatch: VizieR-Server fuer triceratops.triceratops.Vizier ---
import triceratops.triceratops as tr_mod
from astroquery.vizier import Vizier as _Vizier


def _vizier_factory(*args, **kwargs):
    kwargs.setdefault("vizier_server", VIZIER_SERVER)
    return _Vizier(*args, **kwargs)


tr_mod.Vizier = _vizier_factory

# --- Monkeypatch: query_gaia_background ueber VizieR statt ESA-TAP ---
import triceratops.funcs as tr_funcs
from pandas import DataFrame
from math import pi


def query_gaia_background_via_vizier(RA, Dec, ID, field=0.1, mag_limit=21.0, verbose=1):
    radius_arcsec = np.sqrt(field / pi) * 3600.0
    try:
        v = _Vizier(columns=["*"], row_limit=-1, vizier_server=VIZIER_SERVER)
        res = v.query_region(f"{RA} {Dec}", radius=f"{radius_arcsec}s", catalog="I/355/gaiadr3")
        if len(res) == 0 or len(res[0]) == 0:
            if verbose:
                print("Gaia DR3 (VizieR) returned no field stars.")
            return None
        t = res[0]
    except Exception as exc:
        if verbose:
            print(f"Gaia DR3 (VizieR) query failed ({exc}). Scenarios needing a field-star "
                  "population will be skipped.")
        return None

    Gmag = np.asarray(t["Gmag"], dtype=float)
    BPmag = np.asarray(t["BPmag"], dtype=float)
    RPmag = np.asarray(t["RPmag"], dtype=float)
    plx = np.asarray(t["Plx"], dtype=float)
    plx_err = np.asarray(t["e_Plx"], dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        plx_snr = np.where(plx_err > 0, plx / plx_err, np.nan)
    keep = Gmag < mag_limit
    Gmag, BPmag, RPmag, plx, plx_snr = Gmag[keep], BPmag[keep], RPmag[keep], plx[keep], plx_snr[keep]
    if len(Gmag) == 0:
        if verbose:
            print("Gaia DR3 (VizieR) returned no field stars below the magnitude limit.")
        return None

    Tmag = tr_funcs.gaia_to_Tmag(Gmag, BPmag, RPmag)

    def seq_table(xcol, ycol):
        x, y = tr_funcs.mamajek_column(xcol), tr_funcs.mamajek_column(ycol)
        keepv = np.isfinite(x) & np.isfinite(y)
        x, y = x[keepv], y[keepv]
        order = np.argsort(x)
        x, y = x[order], y[order]
        keepv2 = np.concatenate(([True], np.diff(x) > 1e-9))
        return x[keepv2], y[keepv2]

    cx, cy = seq_table("BpRp", "Teff")
    Teff = np.interp(BPmag - RPmag, cx, cy, left=cy[0], right=cy[-1])
    tx, ty = seq_table("Teff", "Msun")
    mass = np.interp(Teff, tx, ty)
    tx, ty = seq_table("Teff", "R_Rsun")
    rad = np.interp(Teff, tx, ty)
    tx, ty = seq_table("Teff", "M_G")
    M_G = np.interp(Teff, tx, ty)
    tx, ty = seq_table("Teff", "M_J")
    M_J = np.interp(Teff, tx, ty)
    tx, ty = seq_table("Teff", "M_Ks")
    M_Ks = np.interp(Teff, tx, ty)
    tx, ty = seq_table("Teff", "JH")
    JH = np.interp(Teff, tx, ty)

    Msun, Rsun, G = tr_funcs.Msun, tr_funcs.Rsun, tr_funcs.G
    logg = np.log10(G * (mass * Msun) / (rad * Rsun) ** 2)
    use_plx = np.isfinite(plx) & (plx > 0.0) & (plx_snr > 5.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        dmod = np.where(
            use_plx,
            5.0 * np.log10(1000.0 / np.where(plx > 0.0, plx, np.nan)) - 5.0,
            Gmag - M_G,
        )

    good = np.isfinite(Teff) & np.isfinite(mass) & np.isfinite(dmod)
    rows = np.column_stack([
        mass[good], logg[good], np.log10(Teff[good]),
        np.zeros(np.sum(good)), Tmag[good],
        (M_J + dmod)[good], (M_J - JH + dmod)[good], (M_Ks + dmod)[good],
    ])
    if len(rows) == 0:
        if verbose:
            print("Gaia DR3 (VizieR) field stars could not be characterized.")
        return None

    df = DataFrame(rows, columns=["Mact", "logg", "logTe", "[M/H]", "TESS", "J", "H", "Ks"])
    fname = str(ID) + "_gaia_background.csv"
    df.to_csv(fname, index=False)
    if verbose:
        print(f"Gaia DR3 (VizieR-Spiegel): {len(df)} Hintergrundsterne gefunden (G < {mag_limit}).")
    return fname


tr_mod.query_gaia_background = query_gaia_background_via_vizier

import triceratops.triceratops as tr  # noqa: E402  (nach Monkeypatch erneut importieren)

OUT_DIR = "results/vetting"
CANDIDATES = {
    "349376399": {"period": 2.9237507529150246, "t0": 3666.686528674148, "duration": 0.03173416477841009,
                  "depth": 419e-6},
    "306472525": {"period": 5.093195695463917, "t0": 2037.3098139536673, "duration": 0.04593110880287879,
                  "depth": 113e-6},
}

SUMMARY_PATH = f"{OUT_DIR}/triceratops_summary.json"
try:
    with open(SUMMARY_PATH) as f:
        summary = json.load(f)
except FileNotFoundError:
    summary = {}

for tic_id, p in CANDIDATES.items():
    if summary.get(tic_id, {}).get("status") == "ok":
        print(f"\n=== TIC {tic_id} === bereits erfolgreich berechnet, uebersprungen.", flush=True)
        continue
    print(f"\n=== TIC {tic_id} ===", flush=True)
    period, t0, duration, depth = p["period"], p["t0"], p["duration"], p["depth"]

    search = lk.search_lightcurve(f"TIC {tic_id}", mission="TESS", author="SPOC", exptime=120)
    all_sectors = sorted({int(row["mission"].split()[-1]) for row in search.table})
    # Aus Laufzeitgruenden (TESScut-Download pro Sektor) auf eine repraesentative
    # Auswahl begrenzen: erster, mittlerer und letzter Sektor sowie bis zu 2 weitere.
    if len(all_sectors) > 4:
        idx = sorted(set([0, len(all_sectors) // 3, 2 * len(all_sectors) // 3, len(all_sectors) - 1]))
        sectors = np.array([all_sectors[i] for i in idx])
    else:
        sectors = np.array(all_sectors)
    print(f"  Verwende {len(sectors)} von {len(all_sectors)} Sektoren fuer triceratops: {sectors}", flush=True)
    lc_collection = search.download_all()
    lc = lc_collection.stitch().remove_nans()
    flat = lc.flatten(window_length=401)
    time_abs = flat.time.value
    flux = flat.flux.value

    epoch = np.round((time_abs - t0) / period)
    phase = (time_abs - t0) / period - epoch
    half_dur_phase = (duration / period) / 2
    window_phase = 10 * half_dur_phase
    mask = np.abs(phase) < window_phase
    time_days = phase[mask] * period  # Tage relativ zur naechsten Transitmitte
    flux_window = flux[mask]
    out_mask_local = np.abs(phase[mask]) > 3 * half_dur_phase
    flux_err = float(np.std(flux_window[out_mask_local]))
    order = np.argsort(time_days)
    time_days, flux_window = time_days[order], flux_window[order]

    print(f"  {len(time_days)} Datenpunkte im Fenster +-{window_phase*period*24:.2f} h um die Transitmitte, "
          f"flux_err={flux_err*1e6:.1f} ppm", flush=True)

    target = tr.target(
        ID=int(tic_id), sectors=sectors, mission="TESS",
        search_radius=5,
        background_population_source="gaia",
    )
    target.calc_depths(tdepth=depth)

    try:
        # Diese Version von triceratops gibt aus calc_probs() nichts zurueck
        # (die Funktion endet mit einem bloßen "return"); die Ergebnisse
        # werden statt dessen als Attribute auf dem target-Objekt abgelegt.
        target.calc_probs(
            time=time_days, flux_0=flux_window, flux_err_0=flux_err,
            P_orb=period, N=5_000, parallel=False, verbose=1,
        )
        probs_df, fpp, nfpp = target.probs, target.FPP, target.NFPP
        print(f"  FPP = {fpp:.4f}, NFPP = {nfpp:.4f}", flush=True)
        probs_df.to_csv(f"{OUT_DIR}/tic{tic_id}/triceratops_scenario_probs.csv", index=False)
        summary[tic_id] = {
            "fpp": float(fpp), "nfpp": float(nfpp),
            "n_sectors_used": len(sectors),
            "n_points_in_window": len(time_days),
            "flux_err_ppm": flux_err * 1e6,
            "status": "ok",
        }
    except Exception as e:
        print(f"  FEHLER bei calc_probs: {e}", flush=True)
        summary[tic_id] = {"status": f"error: {e}"}

    # sofort speichern (checkpoint), damit ein Abbruch/Neustart nicht den
    # bereits fertigen Kandidaten verliert
    with open(SUMMARY_PATH, "w") as f:
        json.dump(summary, f, indent=2)

print("\nFertig. Zusammenfassung: results/vetting/triceratops_summary.json")
