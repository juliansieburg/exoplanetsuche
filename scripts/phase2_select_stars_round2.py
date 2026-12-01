"""Phase 2 Runde 2: Waehle weitere 50 Sterne (gleiche Kriterien wie Runde 1,
aber ohne Ueberschneidung mit den bereits in Runde 1 ausgewaehlten Sternen)."""
import csv
import random
import urllib.request
import warnings

from astropy.table import Table
from astroquery.mast import Catalogs, Observations

warnings.filterwarnings("ignore")

random.seed(1337)  # anderer Seed als Runde 1

N_TARGET = 50
MIN_SECTORS = 3
TMAG_RANGE = (9, 12)

print("Lade TOI-Liste von ExoFOP ...")
url = "https://exofop.ipac.caltech.edu/tess/download_toi.php?output=csv"
req = urllib.request.Request(url, headers={"User-Agent": "exoplanet-research-script"})
with urllib.request.urlopen(req, timeout=60) as resp:
    toi_csv = resp.read().decode("utf-8", errors="replace")

toi_tic_ids = set()
reader = csv.DictReader(toi_csv.splitlines())
for row in reader:
    toi_tic_ids.add(str(row["TIC ID"]).strip())
print(f"{len(toi_tic_ids)} TIC IDs in der TOI-Liste.")

already_selected = set()
with open("results/phase2/selected_stars.csv") as f:
    for row in csv.DictReader(f):
        already_selected.add(row["tic_id"])
print(f"{len(already_selected)} Sterne aus Runde 1 werden ausgeschlossen.")

print("Suche Kandidaten in der suedlichen TESS Continuous Viewing Zone (nahe eklipt. Pol) ...")
tic_candidates = Catalogs.query_criteria(
    catalog="Tic", Tmag=list(TMAG_RANGE), eclat=[-90, -78]
)
print(f"{len(tic_candidates)} TIC-Eintraege mit Tmag {TMAG_RANGE} im CVZ-Bereich gefunden.")

candidate_ids = [str(row["ID"]) for row in tic_candidates]
random.shuffle(candidate_ids)
tmag_lookup = {str(row["ID"]): float(row["Tmag"]) for row in tic_candidates}

selected = []
checked = 0
batch_size = 40

i = 0
while len(selected) < N_TARGET and i < len(candidate_ids):
    batch = candidate_ids[i : i + batch_size]
    i += batch_size
    batch = [tid for tid in batch if tid not in toi_tic_ids and tid not in already_selected]
    if not batch:
        continue
    checked += len(batch)
    try:
        obs = Observations.query_criteria(
            target_name=batch,
            obs_collection="TESS",
            dataproduct_type="timeseries",
            t_exptime=120,
        )
    except Exception as e:
        print(f"Fehler bei Batch: {e}")
        continue

    if len(obs) == 0:
        continue

    tbl = Table(obs)
    for tid in batch:
        mask = tbl["target_name"] == tid
        n_sectors = len(set(tbl["sequence_number"][mask]))
        if n_sectors >= MIN_SECTORS:
            selected.append({"tic_id": tid, "tmag": tmag_lookup[tid], "n_sectors": n_sectors})
            print(f"  ausgewaehlt: TIC {tid} (Tmag={tmag_lookup[tid]:.2f}, {n_sectors} Sektoren) "
                  f"[{len(selected)}/{N_TARGET}]")
        if len(selected) >= N_TARGET:
            break

print(f"\n{checked} Sterne geprueft, {len(selected)} ausgewaehlt.")

with open("results/phase2/selected_stars_round2.csv", "w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=["tic_id", "tmag", "n_sectors"])
    writer.writeheader()
    for row in selected:
        writer.writerow(row)

print("Gespeichert: results/phase2/selected_stars_round2.csv")
