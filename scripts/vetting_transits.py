"""Vetting Schritt 2: Einzeltransite pro Sektor plotten, Tiefenkonsistenz pruefen."""
import csv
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
WINDOW_FACTOR = 5  # Fenstergroesse = WINDOW_FACTOR * Transitdauer (halbseitig)


def transit_epochs_in_range(t0, period, t_start, t_end):
    n_min = int(np.ceil((t_start - t0) / period))
    n_max = int(np.floor((t_end - t0) / period))
    return [t0 + n * period for n in range(n_min, n_max + 1)]


def depth_estimate(time, flux, t_center, duration):
    half_win = WINDOW_FACTOR * duration / 2
    half_dur = duration / 2
    in_mask = np.abs(time - t_center) < half_dur
    out_mask = (np.abs(time - t_center) >= half_dur) & (np.abs(time - t_center) < half_win)
    if in_mask.sum() < 2 or out_mask.sum() < 5:
        return None, None, None, None
    out_mean = np.mean(flux[out_mask])
    out_std = np.std(flux[out_mask])
    in_mean = np.mean(flux[in_mask])
    in_err = out_std / np.sqrt(in_mask.sum())
    depth = out_mean - in_mean
    depth_err = np.sqrt(in_err**2 + (out_std / np.sqrt(out_mask.sum())) ** 2)
    return depth, depth_err, in_mask.sum(), out_mask.sum()


all_summaries = {}

for tic_id, params in CANDIDATES.items():
    period, t0, duration = params["period"], params["t0"], params["duration"]
    print(f"\n=== TIC {tic_id}: P={period:.4f} T0={t0:.4f} dur={duration*24:.2f}h ===")
    outdir = f"{OUT_DIR}/tic{tic_id}"

    search = lk.search_lightcurve(f"TIC {tic_id}", mission="TESS", author="SPOC", exptime=120)
    lc_collection = search.download_all()
    print(f"  {len(lc_collection)} Sektoren geladen.")

    epoch_records = []

    for lc in lc_collection:
        sector = lc.meta.get("SECTOR", "?")
        lc_clean = lc.remove_nans()
        flat = lc_clean.flatten(window_length=401)
        time = flat.time.value
        flux = flat.flux.value

        t_start, t_end = time.min(), time.max()
        epochs = transit_epochs_in_range(t0, period, t_start, t_end)
        if not epochs:
            continue

        half_win = WINDOW_FACTOR * duration / 2
        n_cols = min(len(epochs), 6)
        n_rows = int(np.ceil(len(epochs) / n_cols))
        fig, axes = plt.subplots(n_rows, n_cols, figsize=(3 * n_cols, 2.5 * n_rows), squeeze=False)

        for i, t_c in enumerate(epochs):
            ax = axes[i // n_cols][i % n_cols]
            mask = np.abs(time - t_c) < half_win
            if mask.sum() < 5:
                ax.set_visible(False)
                continue
            tt = (time[mask] - t_c) * 24.0  # Stunden relativ zum Transitzentrum
            ff = flux[mask]
            ax.scatter(tt, ff, s=4, color="gray", alpha=0.6)
            ax.axvspan(-duration * 24 / 2, duration * 24 / 2, color="red", alpha=0.15)
            ax.set_title(f"S{sector} n={i}", fontsize=8)
            ax.tick_params(labelsize=7)

            d, d_err, n_in, n_out = depth_estimate(time, flux, t_c, duration)
            if d is not None:
                epoch_records.append({
                    "sector": sector, "epoch_time": t_c, "depth": d, "depth_err": d_err,
                    "n_in": n_in, "n_out": n_out,
                })

        for ax in axes.flat[len(epochs):]:
            ax.set_visible(False)
        fig.suptitle(f"TIC {tic_id} Sektor {sector}: Einzeltransite")
        fig.tight_layout()
        fig.savefig(f"{outdir}/sector_{sector}_transits.png", dpi=120)
        plt.close(fig)

    # Zusammenfassung: Tiefe pro Transit-Epoche
    depths = np.array([r["depth"] for r in epoch_records])
    depth_errs = np.array([r["depth_err"] for r in epoch_records])
    sectors_arr = np.array([r["sector"] for r in epoch_records])

    fig, ax = plt.subplots(figsize=(10, 5))
    x = np.arange(len(depths))
    colors = plt.cm.tab20(np.linspace(0, 1, len(set(sectors_arr.tolist()))))
    sector_to_color = {s: colors[i] for i, s in enumerate(sorted(set(sectors_arr.tolist()), key=str))}
    for s in sorted(set(sectors_arr.tolist()), key=str):
        m = sectors_arr == s
        ax.errorbar(x[m], depths[m] * 1e6, yerr=depth_errs[m] * 1e6, fmt="o", ms=4,
                    color=sector_to_color[s], label=f"Sektor {s}")
    weighted_mean = np.average(depths, weights=1 / depth_errs**2)
    ax.axhline(weighted_mean * 1e6, color="black", ls="--", label=f"gewichtetes Mittel: {weighted_mean*1e6:.0f} ppm")
    ax.set_xlabel("Transit-Index (chronologisch)")
    ax.set_ylabel("Transittiefe [ppm]")
    ax.set_title(f"TIC {tic_id}: Tiefe pro Einzeltransit ({len(depths)} Transite)")
    ax.legend(fontsize=7, ncol=4, loc="upper center", bbox_to_anchor=(0.5, -0.15))
    fig.tight_layout()
    fig.savefig(f"{outdir}/depth_per_transit.png", dpi=150)
    plt.close(fig)

    # Streuung vs. Fehler: Chi^2 der Einzeltiefen um den gewichteten Mittelwert
    chi2 = np.sum(((depths - weighted_mean) / depth_errs) ** 2)
    dof = len(depths) - 1
    std_depth = np.std(depths)

    print(f"  {len(depths)} Einzeltransite, gewichtete mittlere Tiefe = {weighted_mean*1e6:.1f} ppm, "
          f"Streuung (std) = {std_depth*1e6:.1f} ppm, chi2/dof = {chi2/dof:.2f}")

    all_summaries[tic_id] = {
        "n_transits": len(depths),
        "n_sectors": len(set(sectors_arr.tolist())),
        "weighted_mean_depth_ppm": weighted_mean * 1e6,
        "std_depth_ppm": std_depth * 1e6,
        "chi2_per_dof": chi2 / dof,
    }

with open(f"{OUT_DIR}/transit_consistency_summary.json", "w") as f:
    json.dump(all_summaries, f, indent=2)

print("\nFertig. Zusammenfassung gespeichert in results/vetting/transit_consistency_summary.json")
