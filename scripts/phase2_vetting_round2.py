"""Phase 2c: Vetting der TLS-Kandidaten (Fehlalarm-Checks).

Prueft fuer jeden Kandidaten (SDE>9, >=3 Transits):
- Odd/Even Transittiefe (aus TLS-Ergebnis)
- Sekundaere Eklipse bei Phase 0.5 (aus TLS-Ergebnis)
- Bekannt in TOI-Liste / NASA Exoplanet Archive / SIMBAD / VSX?
- Helle(re) Nachbarsterne in Gaia DR3 innerhalb 1 Bogenminute?
- Transitdauer physikalisch plausibel fuer die Sterngroesse?
"""
import csv
import warnings

import numpy as np
from astroquery.ipac.nexsci.nasa_exoplanet_archive import NasaExoplanetArchive
from astroquery.mast import Catalogs
from astroquery.simbad import Simbad
from astroquery.vizier import Vizier

warnings.filterwarnings("ignore")

Simbad.server = "simbad.harvard.edu"
Simbad.add_votable_fields("otype")
VIZIER_SERVER = "vizier.cfa.harvard.edu"

# SIMBAD otype-Praefixe/Codes, die auf Variabilitaet bzw. ein Doppelsternsystem hindeuten
VARIABLE_OTYPE_MARKERS = (
    "V*", "Al*", "EB*", "RR*", "Ce*", "dS*", "Mi*", "SR*", "Pu*", "LP*",
    "Er*", "El*", "RS*", "BY*", "WU*", "EP*", "**", "SB*", "El", "Ec*",
)

TLS_CSV = "results/phase2/tls_results_round2.csv"
SELECTED_CSV = "results/phase2/selected_stars_round2.csv"
OUT_CSV = "results/phase2/vetting_results_round2.csv"

NEIGHBOR_RADIUS_ARCSEC = 60  # 1 Bogenminute
DELTA_MAG_BRIGHT_NEIGHBOR = 5  # Nachbar gilt als "hell genug um zu stoeren" bis 5 mag schwaecher

FIELDNAMES = [
    "tic_id", "period", "sde", "n_transits", "depth", "duration",
    "odd_even_mismatch", "odd_even_flag",
    "secondary_eclipse_sigma", "secondary_eclipse_flag",
    "in_toi", "in_exoplanet_archive", "in_simbad_variable", "in_vsx",
    "n_gaia_neighbors_1arcmin", "brightest_neighbor_dmag", "neighbor_flag",
    "rstar", "mstar", "expected_max_duration_d", "duration_plausible",
    "verdict",
]


def load_toi_ids():
    import csv as _csv
    import urllib.request

    url = "https://exofop.ipac.caltech.edu/tess/download_toi.php?output=csv"
    req = urllib.request.Request(url, headers={"User-Agent": "exoplanet-research-script"})
    with urllib.request.urlopen(req, timeout=60) as resp:
        text = resp.read().decode("utf-8", errors="replace")
    ids = set()
    for row in _csv.DictReader(text.splitlines()):
        ids.add(str(row["TIC ID"]).strip())
    return ids


def check_exoplanet_archive(tic_id):
    try:
        t = NasaExoplanetArchive.query_criteria(
            table="pscomppars", select="pl_name,tic_id", where=f"tic_id like '%{tic_id}%'"
        )
        return len(t) > 0
    except Exception as e:
        print(f"  Exoplanet-Archive Fehler: {e}")
        return None


def check_simbad_vsx(ra, dec):
    in_simbad_var = False
    in_vsx = False
    try:
        s = Simbad.query_region(f"{ra} {dec}", radius=f"{NEIGHBOR_RADIUS_ARCSEC // 2}s")
        if s is not None and len(s) > 0 and "otype" in s.colnames:
            otypes = [str(x) for x in s["otype"]]
            in_simbad_var = any(o in VARIABLE_OTYPE_MARKERS for o in otypes)
    except Exception as e:
        print(f"  SIMBAD Fehler: {e}")
        in_simbad_var = None

    try:
        v = Vizier(columns=["*"], row_limit=20, vizier_server=VIZIER_SERVER)
        res = v.query_region(f"{ra} {dec}", radius=f"{NEIGHBOR_RADIUS_ARCSEC // 2}s", catalog="B/vsx/vsx")
        in_vsx = len(res) > 0 and len(res[0]) > 0
    except Exception as e:
        print(f"  VSX Fehler: {e}")
        in_vsx = None

    return in_simbad_var, in_vsx


SELF_MATCH_ARCSEC = 3.0  # Quelle gilt als der Zielstern selbst, nicht als Nachbar


def check_gaia_neighbors(ra, dec, target_gmag):
    try:
        v = Vizier(columns=["*"], row_limit=200, vizier_server=VIZIER_SERVER)
        res = v.query_region(f"{ra} {dec}", radius=f"{NEIGHBOR_RADIUS_ARCSEC}s", catalog="I/355/gaiadr3")
        if len(res) == 0:
            return 0, None
        t = res[0]
        cos_dec = np.cos(np.radians(dec))
        sep_arcsec = np.sqrt(
            ((np.asarray(t["RA_ICRS"], dtype=float) - ra) * cos_dec) ** 2
            + (np.asarray(t["DE_ICRS"], dtype=float) - dec) ** 2
        ) * 3600.0
        is_neighbor = sep_arcsec > SELF_MATCH_ARCSEC
        n = int(is_neighbor.sum())
        if target_gmag is not None and "Gmag" in t.colnames:
            dmags = [
                float(g) - float(target_gmag)
                for g, keep in zip(t["Gmag"], is_neighbor)
                if keep and not np.ma.is_masked(g)
            ]
            brightest_dmag = min(dmags) if dmags else None
        else:
            brightest_dmag = None
        return n, brightest_dmag
    except Exception as e:
        print(f"  Gaia-Nachbarn Fehler: {e}")
        return None, None


def expected_max_duration(period_days, rstar_rsun, mstar_msun):
    """T14 (b=0, Rp<<Rstar) in Tagen, nach Kepler fuer kreisfoermige Bahn."""
    if rstar_rsun is None or mstar_msun is None or mstar_msun <= 0:
        return None
    period_yr = period_days / 365.25
    a_au = (mstar_msun * period_yr ** 2) ** (1 / 3)
    a_rsun = a_au * 215.032
    if a_rsun <= 0:
        return None
    return (period_days / np.pi) * (rstar_rsun / a_rsun)


print("Lade TOI-Liste ...")
toi_ids = load_toi_ids()

with open(TLS_CSV) as f:
    tls_rows = {r["tic_id"]: r for r in csv.DictReader(f)}

candidates = [r for r in tls_rows.values() if r.get("passes_filter") == "True"]
print(f"{len(candidates)} Kandidaten werden geprueft.\n")

out_rows = []
for r in candidates:
    tic_id = r["tic_id"]
    period = float(r["period"])
    sde = float(r["sde"])
    n_transits = int(r["n_transits"])
    depth = float(r["depth"])
    duration = float(r["duration"])
    odd_even = float(r["odd_even_mismatch"])
    sec_sigma = float(r["secondary_eclipse_sigma"])

    print(f"=== TIC {tic_id}: P={period:.4f}d SDE={sde:.1f} ===")

    tic_info = Catalogs.query_criteria(catalog="Tic", ID=tic_id)
    ra, dec = float(tic_info["ra"][0]), float(tic_info["dec"][0])
    rstar = float(tic_info["rad"][0]) if not np.ma.is_masked(tic_info["rad"][0]) else None
    mstar = float(tic_info["mass"][0]) if not np.ma.is_masked(tic_info["mass"][0]) else None
    tmag = float(tic_info["Tmag"][0])

    in_toi = tic_id in toi_ids
    in_exo_archive = check_exoplanet_archive(tic_id)
    in_simbad_var, in_vsx = check_simbad_vsx(ra, dec)
    n_neighbors, brightest_dmag = check_gaia_neighbors(ra, dec, tmag)

    odd_even_flag = odd_even > 3.0
    secondary_flag = sec_sigma > 5.0
    neighbor_flag = (brightest_dmag is not None) and (brightest_dmag < DELTA_MAG_BRIGHT_NEIGHBOR)

    exp_dur = expected_max_duration(period, rstar, mstar)
    duration_plausible = (exp_dur is not None) and (duration <= exp_dur * 1.5)

    flags = []
    if depth > 0.02:
        flags.append("Tiefe_zu_gross")
    if odd_even_flag:
        flags.append("OddEven")
    if secondary_flag:
        flags.append("SekEklipse")
    if in_toi:
        flags.append("in_TOI")
    if in_exo_archive:
        flags.append("in_ExoArchive")
    if in_vsx:
        flags.append("in_VSX")
    if neighbor_flag:
        flags.append("heller_Nachbar")
    if exp_dur is not None and not duration_plausible:
        flags.append("Dauer_unplausibel")

    if flags:
        verdict = "Falschalarm-Verdacht: " + ",".join(flags)
    else:
        verdict = "besteht alle automatischen Checks"

    print(f"  -> {verdict}\n")

    out_rows.append({
        "tic_id": tic_id, "period": period, "sde": sde, "n_transits": n_transits,
        "depth": depth, "duration": duration,
        "odd_even_mismatch": odd_even, "odd_even_flag": odd_even_flag,
        "secondary_eclipse_sigma": sec_sigma, "secondary_eclipse_flag": secondary_flag,
        "in_toi": in_toi, "in_exoplanet_archive": in_exo_archive,
        "in_simbad_variable": in_simbad_var, "in_vsx": in_vsx,
        "n_gaia_neighbors_1arcmin": n_neighbors, "brightest_neighbor_dmag": brightest_dmag,
        "neighbor_flag": neighbor_flag,
        "rstar": rstar, "mstar": mstar,
        "expected_max_duration_d": exp_dur, "duration_plausible": duration_plausible,
        "verdict": verdict,
    })

with open(OUT_CSV, "w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=FIELDNAMES)
    writer.writeheader()
    writer.writerows(out_rows)

print(f"Gespeichert: {OUT_CSV}")
