"""Vetting Schritt 3: Odd/Even-Vergleich mit Fehlerbalken, Sekundaereklipse, Transitform."""
import json
import warnings

import lightkurve as lk
import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

warnings.filterwarnings("ignore")

CANDIDATES = {
    "349376399": {"period": 2.9237507529150246, "t0": 3666.686528674148, "duration": 0.03173416477841009},
    "306472525": {"period": 5.093195695463917, "t0": 2037.3098139536673, "duration": 0.04593110880287879},
}

OUT_DIR = "results/vetting"
N_BINS = 60


def binned_stats_range(phase, flux, lo, hi, n_bins):
    bins = np.linspace(lo, hi, n_bins + 1)
    idx = np.digitize(phase, bins) - 1
    centers, means, sems, counts = [], [], [], []
    for i in range(n_bins):
        m = idx == i
        if m.sum() == 0:
            continue
        centers.append((bins[i] + bins[i + 1]) / 2)
        means.append(np.mean(flux[m]))
        sems.append(np.std(flux[m]) / np.sqrt(m.sum()))
        counts.append(m.sum())
    return np.array(centers), np.array(means), np.array(sems), np.array(counts)


def binned_stats(phase, flux, n_bins):
    return binned_stats_range(phase, flux, -0.5, 0.5, n_bins)


def depth_from_region(phase, flux, half_width_phase):
    half_dur = half_width_phase
    out_mask = np.abs(phase) > 3 * half_dur
    in_mask = np.abs(phase) < half_dur
    out_mean = np.mean(flux[out_mask])
    out_std = np.std(flux[out_mask])
    in_mean = np.mean(flux[in_mask])
    in_err = out_std / np.sqrt(in_mask.sum())
    out_err = out_std / np.sqrt(out_mask.sum())
    depth = out_mean - in_mean
    depth_err = np.sqrt(in_err**2 + out_err**2)
    return depth, depth_err, in_mask.sum(), out_mask.sum()


summary = {}

for tic_id, params in CANDIDATES.items():
    period, t0, duration = params["period"], params["t0"], params["duration"]
    print(f"\n=== TIC {tic_id}: P={period:.4f} dur={duration*24:.2f}h ===")
    outdir = f"{OUT_DIR}/tic{tic_id}"

    search = lk.search_lightcurve(f"TIC {tic_id}", mission="TESS", author="SPOC", exptime=120)
    lc_collection = search.download_all()
    lc = lc_collection.stitch().remove_nans()
    flat = lc.flatten(window_length=401)
    time = flat.time.value
    flux = flat.flux.value

    epoch = np.round((time - t0) / period)
    phase = (time - t0) / period - epoch  # in [-0.5, 0.5)
    is_odd = (epoch % 2) == 1
    is_even = (epoch % 2) == 0

    half_dur_phase = (duration / period) / 2

    # --- Odd/Even Vergleich ---
    d_odd, e_odd, n_in_odd, n_out_odd = depth_from_region(phase[is_odd], flux[is_odd], half_dur_phase)
    d_even, e_even, n_in_even, n_out_even = depth_from_region(phase[is_even], flux[is_even], half_dur_phase)
    diff = d_odd - d_even
    diff_err = np.sqrt(e_odd**2 + e_even**2)
    sigma = abs(diff) / diff_err if diff_err > 0 else np.nan

    print(f"  Odd:  Tiefe={d_odd*1e6:.1f}+-{e_odd*1e6:.1f} ppm (n_in={n_in_odd})")
    print(f"  Even: Tiefe={d_even*1e6:.1f}+-{e_even*1e6:.1f} ppm (n_in={n_in_even})")
    print(f"  Differenz: {diff*1e6:.1f}+-{diff_err*1e6:.1f} ppm -> {sigma:.2f} sigma")

    zoom_lo, zoom_hi = -6 * half_dur_phase, 6 * half_dur_phase
    n_bins_zoom = 24
    fig, ax = plt.subplots(figsize=(9, 5))
    for label, m, color in [("Odd", is_odd, "tab:blue"), ("Even", is_even, "tab:orange")]:
        c, mn, se, cnt = binned_stats_range(phase[m], flux[m], zoom_lo, zoom_hi, n_bins_zoom)
        ax.errorbar(c, (mn - 1) * 1e6, yerr=se * 1e6, fmt="o", ms=4, label=label, color=color)
    ax.axvspan(-half_dur_phase, half_dur_phase, color="gray", alpha=0.15, label="Transitfenster")
    ax.axhline(0, color="black", lw=0.5)
    ax.set_xlabel("Phase")
    ax.set_ylabel("Relativer Fluss - 1 [ppm]")
    ax.set_title(f"TIC {tic_id}: Odd/Even-Vergleich ({sigma:.2f} sigma Differenz)")
    ax.legend()
    fig.tight_layout()
    fig.savefig(f"{outdir}/odd_even_comparison.png", dpi=150)
    plt.close(fig)

    # --- Sekundaereklipse: voller Phasenbereich, binned ---
    c_full, mn_full, se_full, cnt_full = binned_stats(phase, flux, N_BINS)
    # Phase 0.5 <-> -0.5 (Rand des Arrays); verschiebe auf 0..1 fuer Klarheit
    fig, ax = plt.subplots(figsize=(10, 5))
    ax.errorbar(c_full, (mn_full - 1) * 1e6, yerr=se_full * 1e6, fmt="o", ms=4, color="black")
    ax.axvspan(-half_dur_phase, half_dur_phase, color="red", alpha=0.15, label="Primaertransit")
    for edge in (-0.5, 0.5):
        pass
    ax.axvspan(0.5 - half_dur_phase, 0.5, color="blue", alpha=0.15, label="Sekundaerfenster (Phase 0.5)")
    ax.axvspan(-0.5, -0.5 + half_dur_phase, color="blue", alpha=0.15)
    ax.axhline(0, color="gray", lw=0.5)
    ax.set_xlabel("Phase")
    ax.set_ylabel("Relativer Fluss - 1 [ppm]")
    ax.set_title(f"TIC {tic_id}: Volle Phasenkurve (Suche nach Sekundaereklipse)")
    ax.legend()
    fig.tight_layout()
    fig.savefig(f"{outdir}/full_phase_secondary_search.png", dpi=150)
    plt.close(fig)

    half_win_sec = 3 * half_dur_phase
    sec_mask = (np.abs(phase - 0.5) < half_win_sec) | (np.abs(phase + 0.5) < half_win_sec)
    out_mask_full = (np.abs(phase) > 3 * half_dur_phase) & (~sec_mask)
    sec_in_mask = (np.abs(phase - 0.5) < half_dur_phase) | (np.abs(phase + 0.5) < half_dur_phase)
    if sec_in_mask.sum() > 2 and out_mask_full.sum() > 20:
        out_mean = np.mean(flux[out_mask_full])
        out_std = np.std(flux[out_mask_full])
        sec_mean = np.mean(flux[sec_in_mask])
        sec_err = out_std / np.sqrt(sec_in_mask.sum())
        sec_depth = out_mean - sec_mean
        sec_sigma = sec_depth / sec_err if sec_err > 0 else np.nan
    else:
        sec_depth, sec_sigma = np.nan, np.nan
    print(f"  Sekundaereklipse-Tiefe: {sec_depth*1e6:.1f} ppm ({sec_sigma:.2f} sigma)")

    # --- Transitform: zoom binned primary transit profile ---
    c_zoom, mn_zoom, se_zoom, cnt_zoom = binned_stats_range(phase, flux, zoom_lo, zoom_hi, n_bins_zoom)
    fig, ax = plt.subplots(figsize=(7, 5))
    ax.errorbar(c_zoom / half_dur_phase, (mn_zoom - 1) * 1e6,
                yerr=se_zoom * 1e6, fmt="o-", ms=5, color="black")
    ax.axvspan(-1, 1, color="red", alpha=0.1)
    ax.set_xlabel("Phase / (Transitdauer/2)")
    ax.set_ylabel("Relativer Fluss - 1 [ppm]")
    ax.set_title(f"TIC {tic_id}: Transitform (gebinnt, Primaertransit)")
    fig.tight_layout()
    fig.savefig(f"{outdir}/transit_shape.png", dpi=150)
    plt.close(fig)

    summary[tic_id] = {
        "odd_depth_ppm": float(d_odd * 1e6), "odd_depth_err_ppm": float(e_odd * 1e6),
        "even_depth_ppm": float(d_even * 1e6), "even_depth_err_ppm": float(e_even * 1e6),
        "odd_even_diff_ppm": float(diff * 1e6), "odd_even_diff_sigma": float(sigma),
        "secondary_depth_ppm": float(sec_depth * 1e6) if np.isfinite(sec_depth) else None,
        "secondary_sigma": float(sec_sigma) if np.isfinite(sec_sigma) else None,
    }

with open(f"{OUT_DIR}/oddeven_secondary_summary.json", "w") as f:
    json.dump(summary, f, indent=2)

print("\nFertig. Zusammenfassung: results/vetting/oddeven_secondary_summary.json")
