"""Signifikanz Test 2: SDE-Verteilung aller 50 Sterne (Runde 1), Kandidaten markiert."""
import csv

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

CANDIDATES = {"349376399": 9.96015984596216, "306472525": 9.925464027387473}

with open("results/phase2/tls_results.csv") as f:
    rows = [r for r in csv.DictReader(f) if r["status"] == "ok"]

sdes = np.array([float(r["sde"]) for r in rows])
print(f"{len(sdes)} Sterne mit gueltigem TLS-Ergebnis.")
print(f"SDE: min={sdes.min():.2f}, median={np.median(sdes):.2f}, max={sdes.max():.2f}")
for thresh in (9.0, 9.9, 15, 20, 50):
    print(f"  Anzahl mit SDE > {thresh}: {(sdes > thresh).sum()}")

fig, ax = plt.subplots(figsize=(9, 5))
bins = np.linspace(0, min(sdes.max() * 1.05, 60), 40)
ax.hist(sdes, bins=bins, color="lightgray", edgecolor="black", label=f"alle {len(sdes)} Sterne (Runde 1)")
for tic_id, sde in CANDIDATES.items():
    ax.axvline(sde, color="red" if tic_id == "349376399" else "blue", lw=2,
               label=f"TIC {tic_id} (SDE={sde:.2f})")
ax.axvline(9.0, color="black", ls="--", lw=1, label="Auswahlschwelle SDE=9")
ax.set_xlabel("SDE")
ax.set_ylabel("Anzahl Sterne")
ax.set_title("SDE-Verteilung aller durchsuchten Sterne (Runde 1, n=50)")
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig("results/signifikanz/sde_distribution.png", dpi=150)
print("\nGespeichert: results/signifikanz/sde_distribution.png")

# Zoom auf den Bereich 0-20 SDE, da die meisten Sterne (und beide Kandidaten) dort liegen
fig, ax = plt.subplots(figsize=(9, 5))
bins_zoom = np.linspace(0, 20, 40)
ax.hist(sdes[sdes < 20], bins=bins_zoom, color="lightgray", edgecolor="black",
        label=f"Sterne mit SDE<20 (n={int((sdes<20).sum())})")
for tic_id, sde in CANDIDATES.items():
    ax.axvline(sde, color="red" if tic_id == "349376399" else "blue", lw=2,
               label=f"TIC {tic_id} (SDE={sde:.2f})")
ax.axvline(9.0, color="black", ls="--", lw=1, label="Auswahlschwelle SDE=9")
ax.set_xlabel("SDE")
ax.set_ylabel("Anzahl Sterne")
ax.set_title("SDE-Verteilung, Ausschnitt 0-20 (Runde 1, n=50)")
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig("results/signifikanz/sde_distribution_zoom.png", dpi=150)
print("Gespeichert: results/signifikanz/sde_distribution_zoom.png")

n_above_candidates = int((sdes >= 9.9).sum())
print(f"\n{n_above_candidates} von {len(sdes)} Sternen ({n_above_candidates/len(sdes)*100:.1f}%) "
      f"liegen bei SDE >= 9.9, dem Niveau der beiden Kandidaten.")
