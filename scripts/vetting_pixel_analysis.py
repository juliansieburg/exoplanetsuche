"""Vetting Schritt 5: Gaia-Nachbarn (2'), Verduennung, Zentroid-/Differenzbild-Analyse (TPF)."""
import json
import warnings

import lightkurve as lk
import matplotlib
import numpy as np
from astropy.wcs import WCS
from astroquery.mast import Catalogs
from astroquery.vizier import Vizier

matplotlib.use("Agg")
import matplotlib.pyplot as plt

warnings.filterwarnings("ignore")

VIZIER_SERVER = "vizier.cfa.harvard.edu"
OUT_DIR = "results/vetting"
NEIGHBOR_RADIUS_ARCSEC = 120  # 2 Bogenminuten
SELF_MATCH_ARCSEC = 3.0
N_SECTORS_FOR_PIXEL = 4  # pro Kandidat, fuer Zentroid/Differenzbild-Analyse

CANDIDATES = {
    "349376399": {"period": 2.9237507529150246, "t0": 3666.686528674148, "duration": 0.03173416477841009},
    "306472525": {"period": 5.093195695463917, "t0": 2037.3098139536673, "duration": 0.04593110880287879},
}


def gaia_neighbors(ra, dec, target_tmag, radius_arcsec):
    v = Vizier(columns=["*"], row_limit=500, vizier_server=VIZIER_SERVER)
    res = v.query_region(f"{ra} {dec}", radius=f"{radius_arcsec}s", catalog="I/355/gaiadr3")
    if len(res) == 0:
        return []
    t = res[0]
    cos_dec = np.cos(np.radians(dec))
    sep_arcsec = np.sqrt(
        ((np.asarray(t["RA_ICRS"], dtype=float) - ra) * cos_dec) ** 2
        + (np.asarray(t["DE_ICRS"], dtype=float) - dec) ** 2
    ) * 3600.0
    out = []
    for row, sep in zip(t, sep_arcsec):
        if sep < SELF_MATCH_ARCSEC:
            continue
        gmag = float(row["Gmag"]) if not np.ma.is_masked(row["Gmag"]) else None
        out.append({
            "ra": float(row["RA_ICRS"]), "dec": float(row["DE_ICRS"]),
            "sep_arcsec": float(sep), "gmag": gmag,
            "dmag_vs_target": (gmag - target_tmag) if gmag is not None else None,
        })
    out.sort(key=lambda d: d["sep_arcsec"])
    return out


def dilution_fraction(neighbors, target_tmag):
    """Grober Verduennungsanteil: Summe der Nachbarflues relativ zur Gesamtflues
    innerhalb von 1 TESS-Pixel (21'') um das Ziel, unter Annahme Flux ~ 10^(-0.4*mag)."""
    f_target = 10 ** (-0.4 * target_tmag)
    f_neighbors = 0.0
    for n in neighbors:
        if n["sep_arcsec"] <= 21.0 and n["gmag"] is not None:
            f_neighbors += 10 ** (-0.4 * n["gmag"])
    return f_neighbors / (f_target + f_neighbors) if (f_target + f_neighbors) > 0 else 0.0


summary = {}

for tic_id, params in CANDIDATES.items():
    period, t0, duration = params["period"], params["t0"], params["duration"]
    print(f"\n=== TIC {tic_id} ===")
    outdir = f"{OUT_DIR}/tic{tic_id}"

    tic_info = Catalogs.query_criteria(catalog="Tic", ID=tic_id)
    ra, dec = float(tic_info["ra"][0]), float(tic_info["dec"][0])
    tmag = float(tic_info["Tmag"][0])

    neighbors = gaia_neighbors(ra, dec, tmag, NEIGHBOR_RADIUS_ARCSEC)
    n_within_1px = sum(1 for n in neighbors if n["sep_arcsec"] <= 21.0)
    n_within_2arcmin = len(neighbors)
    dilution = dilution_fraction(neighbors, tmag)
    print(f"  {n_within_2arcmin} Gaia-Nachbarn innerhalb 2', davon {n_within_1px} innerhalb 1 TESS-Pixel (21'')")
    print(f"  grober Verduennungsanteil (Nachbarn <21''): {dilution*100:.2f}%")
    if neighbors:
        closest = neighbors[0]
        print(f"  naechster Nachbar: {closest['sep_arcsec']:.1f}'' entfernt, "
              f"Gmag={closest['gmag']}, dmag={closest['dmag_vs_target']}")

    # --- TPF-basierte Zentroid-/Differenzbild-Analyse ---
    search = lk.search_targetpixelfile(f"TIC {tic_id}", mission="TESS", author="SPOC", exptime=120)
    n_use = min(N_SECTORS_FOR_PIXEL, len(search))
    print(f"  Lade {n_use} von {len(search)} TPF-Sektoren fuer Zentroid-Analyse ...")
    tpf_collection = search[:n_use].download_all()

    centroid_shifts = []
    for tpf in tpf_collection:
        sector = tpf.meta.get("SECTOR", "?")
        time = tpf.time.value
        flux = tpf.flux.value  # (ntime, ny, nx)
        quality = np.asarray(tpf.quality) if hasattr(tpf, "quality") else np.zeros(len(time))
        good = (quality == 0) & np.isfinite(flux).all(axis=(1, 2))

        epoch = np.round((time - t0) / period)
        phase = (time - t0) / period - epoch
        half_dur_phase = (duration / period) / 2

        in_mask = good & (np.abs(phase) < half_dur_phase)
        out_mask = good & (np.abs(phase) > 3 * half_dur_phase) & (np.abs(phase) < 10 * half_dur_phase)

        if in_mask.sum() < 3 or out_mask.sum() < 10:
            print(f"    Sektor {sector}: zu wenige Datenpunkte fuer Differenzbild, uebersprungen.")
            continue

        img_in = np.nanmedian(flux[in_mask], axis=0)
        img_out = np.nanmedian(flux[out_mask], axis=0)
        diff_img = img_out - img_in  # positiv = Licht fehlt waehrend Transit = Quelle des Signals

        ny, nx = diff_img.shape
        yy, xx = np.mgrid[0:ny, 0:nx]

        def centroid(img):
            img_pos = np.clip(img, 0, None)
            tot = np.nansum(img_pos)
            if tot <= 0:
                return None, None
            cx = np.nansum(img_pos * xx) / tot
            cy = np.nansum(img_pos * yy) / tot
            return cx, cy

        cx_diff, cy_diff = centroid(diff_img)
        cx_out, cy_out = centroid(img_out)

        pix_scale = 21.0  # arcsec/pixel TESS
        if cx_diff is not None and cx_out is not None:
            shift_pix = np.hypot(cx_diff - cx_out, cy_diff - cy_out)
            shift_arcsec = shift_pix * pix_scale
        else:
            shift_arcsec = None

        fig, axes = plt.subplots(1, 3, figsize=(13, 4))
        for ax, img, title in zip(
            axes, [img_out, img_in, diff_img],
            ["Out-of-Transit (Median)", "In-Transit (Median)", "Differenz (Out - In)"]
        ):
            im = ax.imshow(img, origin="lower", cmap="viridis")
            ax.set_title(title, fontsize=9)
            plt.colorbar(im, ax=ax, fraction=0.046)
        if cx_out is not None:
            axes[0].plot(cx_out, cy_out, "r+", ms=15, mew=2)
        if cx_diff is not None:
            axes[2].plot(cx_diff, cy_diff, "r+", ms=15, mew=2, label="Zentroid Differenzbild")
            axes[2].plot(cx_out, cy_out, "w+", ms=15, mew=2, label="Zentroid Zielstern (out-of-transit)")
            axes[2].legend(fontsize=6, loc="upper right")
        fig.suptitle(f"TIC {tic_id} Sektor {sector}: Differenzbild-Analyse "
                      f"(Zentroid-Shift = {shift_arcsec:.2f}'' falls angegeben)"
                      if shift_arcsec is not None else f"TIC {tic_id} Sektor {sector}")
        fig.tight_layout()
        fig.savefig(f"{outdir}/tpf_diffimage_sector_{sector}.png", dpi=130)
        plt.close(fig)

        centroid_shifts.append({"sector": str(sector), "shift_arcsec": float(shift_arcsec) if shift_arcsec is not None else None})
        print(f"    Sektor {sector}: Zentroid-Shift = {shift_arcsec:.3f}'' (1 TESS-Pixel = 21'')"
              if shift_arcsec is not None else f"    Sektor {sector}: Zentroid nicht berechenbar")

    shifts = [c["shift_arcsec"] for c in centroid_shifts if c["shift_arcsec"] is not None]
    max_shift = max(shifts) if shifts else None
    mean_shift = float(np.mean(shifts)) if shifts else None

    summary[tic_id] = {
        "ra": ra, "dec": dec, "tmag": tmag,
        "n_gaia_neighbors_2arcmin": n_within_2arcmin,
        "n_gaia_neighbors_1pixel": n_within_1px,
        "closest_neighbor_arcsec": neighbors[0]["sep_arcsec"] if neighbors else None,
        "closest_neighbor_dmag": neighbors[0]["dmag_vs_target"] if neighbors else None,
        "dilution_fraction_within_1pixel": dilution,
        "centroid_shifts": centroid_shifts,
        "max_centroid_shift_arcsec": max_shift,
        "mean_centroid_shift_arcsec": mean_shift,
    }

with open(f"{OUT_DIR}/pixel_analysis_summary.json", "w") as f:
    json.dump(summary, f, indent=2)

print("\nFertig. Zusammenfassung: results/vetting/pixel_analysis_summary.json")
