"""Signifikanz Test 5: Hat die SPOC-Pipeline fuer diese Sterne einen TCE erzeugt?

Ein TCE (Threshold Crossing Event) wird von der offiziellen SPOC-Pipeline der
NASA erzeugt, wenn deren eigene (unabhaengige) Transitsuche ein Signal ueber
der Schwelle findet. Falls ja, existieren "Data Validation" (DV) Produkte
(_dvr.pdf, _dvs.pdf, _dvm.fits, _dvt.fits) fuer den jeweiligen Sektor.
"""
import json
import warnings

from astroquery.mast import Observations

warnings.filterwarnings("ignore")

CANDIDATES = ["349376399", "306472525"]
OUT_JSON = "results/signifikanz/tce_check.json"

summary = {}

for tic_id in CANDIDATES:
    print(f"\n=== TIC {tic_id} ===")
    obs = Observations.query_criteria(
        target_name=tic_id, obs_collection="TESS", dataproduct_type="timeseries", t_exptime=120
    )
    print(f"  {len(obs)} Zeitreihen-Beobachtungen gefunden.")
    tce_sectors = []
    for row in obs:
        sector = row["sequence_number"]
        try:
            products = Observations.get_product_list(row)
        except Exception as e:
            print(f"    Sektor {sector}: Fehler beim Abrufen der Produktliste: {e}")
            continue
        fnames = [str(f).lower() for f in products["productFilename"]]
        dv_files = [f for f in fnames if any(tag in f for tag in ("_dvr", "_dvs", "_dvm", "_dvt"))]
        if dv_files:
            tce_sectors.append(int(sector))
            print(f"    Sektor {sector}: TCE/DV-Produkte gefunden: {dv_files}")
        else:
            print(f"    Sektor {sector}: kein TCE/DV-Produkt gefunden ({len(fnames)} Dateien insgesamt).")

    summary[tic_id] = {
        "n_sectors_checked": len(obs),
        "sectors_with_tce": tce_sectors,
        "has_any_tce": len(tce_sectors) > 0,
    }
    print(f"  -> TCE in {len(tce_sectors)} von {len(obs)} Sektoren: {tce_sectors}")

with open(OUT_JSON, "w") as f:
    json.dump(summary, f, indent=2)

print(f"\nGespeichert: {OUT_JSON}")
