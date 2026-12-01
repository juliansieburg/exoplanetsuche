"""Vetting Schritt 1: Katalog-Checks fuer die zwei finalen Kandidaten.

Prueft TOI, CTOI, NASA Exoplanet Archive, SIMBAD, VSX, TESS-EB-Katalog (Prsa+2022).
"""
import csv
import json
import urllib.request
import warnings

from astroquery.ipac.nexsci.nasa_exoplanet_archive import NasaExoplanetArchive
from astroquery.mast import Catalogs
from astroquery.simbad import Simbad
from astroquery.vizier import Vizier

warnings.filterwarnings("ignore")

Simbad.server = "simbad.harvard.edu"
Simbad.add_votable_fields("otype")
VIZIER_SERVER = "vizier.cfa.harvard.edu"

CANDIDATES = ["349376399", "306472525"]
OUT_JSON = "results/vetting/catalog_checks.json"


def fetch_csv(url):
    req = urllib.request.Request(url, headers={"User-Agent": "exoplanet-research-script"})
    with urllib.request.urlopen(req, timeout=60) as resp:
        text = resp.read().decode("utf-8", errors="replace")
    return list(csv.DictReader(text.splitlines()))


print("Lade TOI-Liste ...")
toi_rows = fetch_csv("https://exofop.ipac.caltech.edu/tess/download_toi.php?output=csv")
print(f"  {len(toi_rows)} TOI-Eintraege")

print("Lade CTOI-Liste ...")
ctoi_rows = fetch_csv("https://exofop.ipac.caltech.edu/tess/download_ctoi.php?output=csv")
print(f"  {len(ctoi_rows)} CTOI-Eintraege")

results = {}
for tic_id in CANDIDATES:
    print(f"\n=== TIC {tic_id} ===")
    entry = {}

    toi_matches = [r for r in toi_rows if str(r["TIC ID"]).strip() == tic_id]
    ctoi_matches = [r for r in ctoi_rows if str(r["TIC ID"]).strip() == tic_id]
    entry["toi_matches"] = toi_matches
    entry["ctoi_matches"] = ctoi_matches
    print(f"  TOI-Treffer: {len(toi_matches)}, CTOI-Treffer: {len(ctoi_matches)}")

    tic_info = Catalogs.query_criteria(catalog="Tic", ID=tic_id)
    ra, dec = float(tic_info["ra"][0]), float(tic_info["dec"][0])
    entry["ra"], entry["dec"] = ra, dec

    try:
        exo = NasaExoplanetArchive.query_criteria(
            table="pscomppars", select="pl_name,tic_id,disc_facility",
            where=f"tic_id like '%{tic_id}%'"
        )
        entry["exoplanet_archive_matches"] = len(exo)
        print(f"  NASA Exoplanet Archive (pscomppars) Treffer: {len(exo)}")
    except Exception as e:
        entry["exoplanet_archive_matches"] = None
        print(f"  NASA Exoplanet Archive Fehler: {e}")

    try:
        exo_toi = NasaExoplanetArchive.query_criteria(
            table="toi", select="toi,tid,tfopwg_disp", where=f"tid={tic_id}"
        )
        entry["exoplanet_archive_toi_matches"] = len(exo_toi)
        entry["exoplanet_archive_toi_disp"] = (
            list(exo_toi["tfopwg_disp"]) if len(exo_toi) else []
        )
        print(f"  NASA Exoplanet Archive (toi-Tabelle) Treffer: {len(exo_toi)} -> "
              f"{entry['exoplanet_archive_toi_disp']}")
    except Exception as e:
        entry["exoplanet_archive_toi_matches"] = None
        print(f"  NASA Exoplanet Archive (toi) Fehler: {e}")

    try:
        s = Simbad.query_region(f"{ra} {dec}", radius="30s")
        if s is not None and len(s) > 0:
            entry["simbad_matches"] = [
                {"main_id": str(row["main_id"]), "otype": str(row["otype"])}
                for row in s
            ]
        else:
            entry["simbad_matches"] = []
        print(f"  SIMBAD (30\"): {entry['simbad_matches']}")
    except Exception as e:
        entry["simbad_matches"] = None
        print(f"  SIMBAD Fehler: {e}")

    try:
        v = Vizier(columns=["*"], row_limit=20, vizier_server=VIZIER_SERVER)
        res = v.query_region(f"{ra} {dec}", radius="30s", catalog="B/vsx/vsx")
        entry["vsx_matches"] = len(res[0]) if len(res) else 0
        print(f"  VSX (30\"): {entry['vsx_matches']} Treffer")
    except Exception as e:
        entry["vsx_matches"] = None
        print(f"  VSX Fehler: {e}")

    try:
        v = Vizier(columns=["*"], row_limit=20, vizier_server=VIZIER_SERVER)
        res = v.query_region(f"{ra} {dec}", radius="60s", catalog="J/ApJS/258/16/tess-ebs")
        entry["tess_eb_matches"] = len(res[0]) if len(res) else 0
        print(f"  TESS-EB-Katalog (Prsa+2022, 60\"): {entry['tess_eb_matches']} Treffer")
    except Exception as e:
        entry["tess_eb_matches"] = None
        print(f"  TESS-EB-Katalog Fehler: {e}")

    results[tic_id] = entry

with open(OUT_JSON, "w") as f:
    json.dump(results, f, indent=2, default=str)

print(f"\nGespeichert: {OUT_JSON}")
