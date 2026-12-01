"""Vetting Schritt 6: Systematik-Checks (Momentum Dumps, Hintergrund, Apertur, Detrending)."""
import json
import warnings

import lightkurve as lk
import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from lightkurve.utils import TessQualityFlags

warnings.filterwarnings("ignore")

CANDIDATES = {
    "349376399": {"period": 2.9237507529150246, "t0": 3666.686528674148, "duration": 0.03173416477841009},
    "306472525": {"period": 5.093195695463917, "t0": 2037.3098139536673, "duration": 0.04593110880287879},
}
OUT_DIR = "results/vetting"
N_SECTORS_FOR_APERTURE_TEST = 4
DESAT_BIT = TessQualityFlags.OPTIONS.get("DesaturationEvent", 32) if hasattr(TessQualityFlags, "OPTIONS") else 32


def depth_from_binned_phase(time, flux, t0, period, duration, n_bins_zoom=24, zoom_factor=6):
    epoch = np.round((time - t0) / period)
    phase = (time - t0) / period - epoch
    half_dur_phase = (duration / period) / 2
    lo, hi = -zoom_factor * half_dur_phase, zoom_factor * half_dur_phase
    in_mask = np.abs(phase) < half_dur_phase
    out_mask = (np.abs(phase) >= half_dur_phase) & (np.abs(phase) < 3 * half_dur_phase)
    if in_mask.sum() < 3 or out_mask.sum() < 10:
        return None, None, phase, half_dur_phase
    out_mean, out_std = np.mean(flux[out_mask]), np.std(flux[out_mask])
    in_mean = np.mean(flux[in_mask])
    depth = out_mean - in_mean
    depth_err = out_std * np.sqrt(1 / in_mask.sum() + 1 / out_mask.sum())
    return depth, depth_err, phase, half_dur_phase


summary = {}

for tic_id, params in CANDIDATES.items():
    period, t0, duration = params["period"], params["t0"], params["duration"]
    print(f"\n=== TIC {tic_id} ===")
    outdir = f"{OUT_DIR}/tic{tic_id}"
    entry = {}

    search_lc = lk.search_lightcurve(f"TIC {tic_id}", mission="TESS", author="SPOC", exptime=120)
    lc_collection = search_lc.download_all()

    # --- 1) Momentum Dumps: fallen Transite auf Desaturation Events? ---
    n_transits_total = 0
    n_transits_near_dump = 0
    dump_window_cadences = 3
    for lc in lc_collection:
        time = lc.time.value
        quality = np.asarray(lc.quality)
        is_dump = (quality.astype(int) & 32) != 0
        dump_times = time[is_dump]

        half_dur = duration / 2
        epoch = np.round((time - t0) / period)
        t_start, t_end = np.nanmin(time), np.nanmax(time)
        n_min = int(np.ceil((t_start - t0) / period))
        n_max = int(np.floor((t_end - t0) / period))
        cadence = np.median(np.diff(np.sort(time)))
        for n in range(n_min, n_max + 1):
            t_c = t0 + n * period
            if t_c < t_start or t_c > t_end:
                continue
            n_transits_total += 1
            if len(dump_times) and np.min(np.abs(dump_times - t_c)) < dump_window_cadences * cadence:
                n_transits_near_dump += 1

    frac_near_dump = n_transits_near_dump / n_transits_total if n_transits_total else None
    print(f"  Momentum Dumps: {n_transits_near_dump}/{n_transits_total} Transite "
          f"({frac_near_dump*100:.1f}%) liegen nahe an einem Desaturation Event")
    entry["momentum_dump_fraction"] = frac_near_dump
    entry["momentum_dump_flag"] = bool((frac_near_dump is not None) and (frac_near_dump > 0.3))

    # --- 2) Hintergrundfluss (SAP_BKG) phasengefaltet ---
    all_time, all_bkg = [], []
    for lc in lc_collection:
        if "sap_bkg" not in lc.colnames:
            continue
        t = lc.time.value
        bkg = np.asarray(lc["sap_bkg"].value, dtype=float)
        ok = np.isfinite(t) & np.isfinite(bkg)
        all_time.append(t[ok])
        all_bkg.append(bkg[ok] / np.nanmedian(bkg[ok]) if np.nanmedian(bkg[ok]) != 0 else bkg[ok])
    if all_time:
        all_time = np.concatenate(all_time)
        all_bkg = np.concatenate(all_bkg)
        bkg_depth, bkg_depth_err, phase_bkg, half_dur_phase = depth_from_binned_phase(
            all_time, all_bkg, t0, period, duration
        )
        print(f"  Hintergrundfluss im Transitfenster: Delta={bkg_depth*1e6 if bkg_depth else float('nan'):.1f} ppm "
              f"+-{bkg_depth_err*1e6 if bkg_depth_err else float('nan'):.1f} ppm (relativ zum Median-Hintergrund)")
        entry["background_depth_ppm"] = float(bkg_depth * 1e6) if bkg_depth is not None else None
        entry["background_depth_err_ppm"] = float(bkg_depth_err * 1e6) if bkg_depth_err is not None else None
        entry["background_correlates_with_transit"] = (
            bkg_depth is not None and bkg_depth_err is not None and bkg_depth_err > 0
            and abs(bkg_depth / bkg_depth_err) > 3
        )
    else:
        entry["background_depth_ppm"] = None
        entry["background_correlates_with_transit"] = None

    # --- 3) Alternative Apertur (TPF) ---
    search_tpf = lk.search_targetpixelfile(f"TIC {tic_id}", mission="TESS", author="SPOC", exptime=120)
    n_use = min(N_SECTORS_FOR_APERTURE_TEST, len(search_tpf))
    tpf_collection = search_tpf[:n_use].download_all()

    default_time, default_flux = [], []
    small_time, small_flux = [], []
    large_time, large_flux = [], []
    for tpf in tpf_collection:
        pipeline_mask = tpf.pipeline_mask
        if pipeline_mask.sum() == 0:
            continue
        # Kleinere Apertur: nur die hellsten Pixel (oberes Quartil im Median-Bild)
        median_img = np.nanmedian(tpf.flux.value, axis=0)
        flat_vals = np.sort(median_img[pipeline_mask].flatten())[::-1]
        if len(flat_vals) >= 2:
            thresh_small = flat_vals[max(0, len(flat_vals) // 2 - 1)]
        else:
            thresh_small = flat_vals[0] if len(flat_vals) else 0
        small_mask = pipeline_mask & (median_img >= thresh_small)
        # Groessere Apertur: Dilatation der pipeline mask um 1 Pixel
        large_mask = pipeline_mask.copy()
        ny, nx = pipeline_mask.shape
        for dy in (-1, 0, 1):
            for dx in (-1, 0, 1):
                shifted = np.zeros_like(pipeline_mask)
                ys, xs = np.where(pipeline_mask)
                ys2, xs2 = ys + dy, xs + dx
                valid = (ys2 >= 0) & (ys2 < ny) & (xs2 >= 0) & (xs2 < nx)
                shifted[ys2[valid], xs2[valid]] = True
                large_mask |= shifted

        for mask, tlist, flist in [
            (pipeline_mask, default_time, default_flux),
            (small_mask, small_time, small_flux),
            (large_mask, large_time, large_flux),
        ]:
            try:
                lc_ap = tpf.to_lightcurve(aperture_mask=mask).remove_nans()
                flat_ap = lc_ap.flatten(window_length=401)
                tlist.append(flat_ap.time.value)
                flist.append(flat_ap.flux.value)
            except Exception as e:
                print(f"    Aperturfehler ({mask.sum()} Pixel): {e}")

    aperture_results = {}
    fig, ax = plt.subplots(figsize=(8, 5))
    for label, tlist, flist, color in [
        ("Pipeline-Apertur", default_time, default_flux, "black"),
        ("Kleinere Apertur", small_time, small_flux, "tab:blue"),
        ("Groessere Apertur", large_time, large_flux, "tab:red"),
    ]:
        if not tlist:
            continue
        t_all = np.concatenate(tlist)
        f_all = np.concatenate(flist)
        d, d_err, phase, half_dur_phase = depth_from_binned_phase(t_all, f_all, t0, period, duration)
        if d is None:
            continue
        aperture_results[label] = {"depth_ppm": float(d * 1e6), "depth_err_ppm": float(d_err * 1e6)}
        print(f"    {label}: Tiefe = {d*1e6:.1f} +- {d_err*1e6:.1f} ppm")

        # gebinnt fuers Plot
        zoom_mask = np.abs(phase) < 6 * half_dur_phase
        bins = np.linspace(-6 * half_dur_phase, 6 * half_dur_phase, 20)
        idx = np.digitize(phase[zoom_mask], bins) - 1
        cs, ms, ses = [], [], []
        for i in range(len(bins) - 1):
            m = idx == i
            if m.sum() == 0:
                continue
            cs.append((bins[i] + bins[i + 1]) / 2 / half_dur_phase)
            ms.append(np.mean(f_all[zoom_mask][m]))
            ses.append(np.std(f_all[zoom_mask][m]) / np.sqrt(m.sum()))
        ax.errorbar(cs, (np.array(ms) - 1) * 1e6, yerr=np.array(ses) * 1e6, fmt="o-", ms=4,
                    label=label, color=color, alpha=0.8)

    ax.axvspan(-1, 1, color="gray", alpha=0.1)
    ax.set_xlabel("Phase / (Transitdauer/2)")
    ax.set_ylabel("Relativer Fluss - 1 [ppm]")
    ax.set_title(f"TIC {tic_id}: Transit mit unterschiedlichen Aperturen")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(f"{outdir}/aperture_comparison.png", dpi=150)
    plt.close(fig)

    entry["aperture_test"] = aperture_results
    depths_list = [v["depth_ppm"] for v in aperture_results.values() if v["depth_ppm"] is not None]
    entry["aperture_depths_consistent"] = (
        len(depths_list) >= 2 and (max(depths_list) - min(depths_list)) < 2 * max(
            [v["depth_err_ppm"] for v in aperture_results.values()], default=1e9
        )
    )

    # --- 4) Alternatives Detrending (anderes window_length) ---
    detrend_results = {}
    for wl, label in [(401, "window=401 (Standard)"), (801, "window=801 (laenger)"), (151, "window=151 (kuerzer)")]:
        t_all, f_all = [], []
        for lc in lc_collection:
            try:
                flat = lc.remove_nans().flatten(window_length=wl)
                t_all.append(flat.time.value)
                f_all.append(flat.flux.value)
            except Exception:
                continue
        if not t_all:
            continue
        t_all, f_all = np.concatenate(t_all), np.concatenate(f_all)
        d, d_err, _, _ = depth_from_binned_phase(t_all, f_all, t0, period, duration)
        if d is not None:
            detrend_results[label] = {"depth_ppm": float(d * 1e6), "depth_err_ppm": float(d_err * 1e6)}
            print(f"    {label}: Tiefe = {d*1e6:.1f} +- {d_err*1e6:.1f} ppm")

    entry["detrending_test"] = detrend_results
    dvals = [v["depth_ppm"] for v in detrend_results.values()]
    entry["detrending_depths_consistent"] = (
        len(dvals) >= 2 and (max(dvals) - min(dvals)) < 2 * max(
            [v["depth_err_ppm"] for v in detrend_results.values()], default=1e9
        )
    )

    summary[tic_id] = entry

with open(f"{OUT_DIR}/systematics_summary.json", "w") as f:
    def _json_default(o):
        if isinstance(o, (np.bool_,)):
            return bool(o)
        if isinstance(o, np.integer):
            return int(o)
        if isinstance(o, np.floating):
            return float(o)
        raise TypeError(f"Object of type {o.__class__.__name__} is not JSON serializable")

    json.dump(summary, f, indent=2, default=_json_default)

print("\nFertig. Zusammenfassung: results/vetting/systematics_summary.json")
