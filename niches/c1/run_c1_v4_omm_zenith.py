"""
Complément v4 : ciel de l'OMM au zénith (mesures SQM / TESS-W de la Réserve de ciel étoilé).

    python niches/c1/run_c1_v4_omm_zenith.py      (après run_c1_v4_omm.py)

Deux cas pour C1 x1 (nominale, EM de référence) et THÉSÉE à l'OMM :
  (a) « OMM zénith »    : continuum x 1,17 (rouge), x 1,29 (vert)
  (b) « OMM référence » : continuum x 1,41 (rouge), x 1,6 (vert) = cas déjà
      calculé par run_c1_v4_omm.py (site « OMM »), renommé ici.
k = 0,15 (rouge) et 0,22 (vert) mag/masse d'air, masse d'air 1,3, seeing 1,8″.
Ajoute les lignes « OMM zénith » à niches_C1.csv, figure1_inputs.csv et pn_M31.csv.
"""

import csv
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
import run_c1_v4_omm as om  # noqa: E402
import run_c1_v4 as v4  # noqa: E402
import run_c1_v3 as v3  # noqa: E402

OUT = om.OUT
om.OMM["red"]["cont"], om.OMM["blue"]["cont"] = 1.17, 1.29      # cas (a)
ZEN, REF = "OMM zénith", "OMM référence"


def main():
    det = []
    for nk, n in v4.NICHES.items():
        for c in (om.C1_OMM, om.TH_OMM):
            det.append(om.run(nk, n, *c[:5], "OMM zénith"))
    pn = []
    for m in v4.PN_MAGS:
        for c in (om.C1_OMM, om.TH_OMM):
            d = om.run("m31pn", om.pn_niche(m, "OMM"), *c[:5], "OMM zénith")
            d["m5007"], d["psf_3arcsec"] = m, om.psf_fraction(om.SEEING["OMM"])
            pn.append(d)
    for d in det + pn:
        d["site"] = ZEN
    v4.write(OUT / "c1_v4_omm_zenith_detail.csv", det + pn)

    # ---------- niches_C1.csv
    rows = list(csv.DictReader(open(OUT / "niches_C1.csv", encoding="utf-8")))
    rows = [r for r in rows if r["site"] != ZEN]
    for r in rows:
        if r["site"] == "OMM":
            r["site"] = REF
    ref = {r["niche"]: float(r["temps_total_h"]) for r in rows if r["instrument"] == "SITELLE"}
    for d in det:
        tot = d["total_s"] / 3600 * d["n_champs"]
        c1 = d["instrument"] == "C1_x1"
        rows.append({"niche": d["niche"], "instrument": d["instrument"], "site": ZEN,
                     "variante_transmission": d["variante_transmission"] + ("" if c1 else " (ciel OMM zénith)"),
                     "cube": d["cube"], "A_V": 0.0 if d["cube"] == "rouge" else v4.NICHES[d["niche_key"]]["A_V"],
                     "raies_critere": d["raies_critere"], "raie_limitante": d["lim"],
                     "EM_raies_critere": d["EM_raies_critere"], "t_point_h": f"{d['total_s'] / 3600:.4g}",
                     "n_champs": d["n_champs"], "temps_total_h": f"{tot:.4g}",
                     "duree_calendaire_ans": f"{tot / (om.H_OMM if c1 else om.HOURS_PER_YEAR['THESEE']):.3g}",
                     "rapport_temps_SITELLE": f"{tot / ref[d['niche']]:.3g}", "mode_detecteur": d["mode"],
                     "duree_calendaire_ans_400h": f"{tot / om.H_OMM_SENS:.3g}" if c1 else ""})
    v4.write(OUT / "niches_C1.csv", rows)

    # ---------- figure1_inputs.csv
    f1 = [r for r in csv.DictReader(open(OUT / "figure1_inputs.csv", encoding="utf-8")) if r["site"] != ZEN]
    for r in f1:
        if r["site"] == "OMM":
            r["site"], r["reference"] = REF, "premières années (OMM référence)"
    d = next(x for x in det if x["niche_key"] == "w4w5" and x["instrument"] == "C1_x1")
    f1.append({"instrument": "C1_x1", "champ_arcmin": 37, "t_point_h": f"{d['total_s'] / 3600:.4g}",
               "heures_par_an": f"{om.H_OMM:g}", "site": ZEN, "variante_transmission": "nominale",
               "reference": "premières années (OMM zénith)"})
    v4.write(OUT / "figure1_inputs.csv", f1)

    # ---------- pn_M31.csv
    old = [r for r in csv.DictReader(open(OUT / "pn_M31.csv", encoding="utf-8")) if r["site"] != ZEN]
    for r in old:
        if r["site"] == "OMM":
            r["site"] = REF
    new = []
    for d in pn:
        tot = d["total_s"] / 3600 * d["n_champs"]
        c1 = d["instrument"] == "C1_x1"
        new.append({"m5007": d["m5007"], "instrument": d["instrument"], "site": ZEN,
                    "variante_transmission": d["variante_transmission"],
                    "OIII_R_equivalent_3arcsec": f"{v3.m5007_to_rayleigh(d['m5007']):.3g}",
                    "t_point_h": f"{d['total_s'] / 3600:.4g}", "pose_h": f"{d['pose_s'] / 3600:.4g}",
                    "n_champs_4deg2": d["n_champs"], "temps_4deg2_h": f"{tot:.4g}",
                    "duree_calendaire_4deg2_ans": f"{tot / (om.H_OMM if c1 else om.HOURS_PER_YEAR['THESEE']):.3g}",
                    "mode_detecteur": d["mode"], "notes": d["notes"], "psf_3arcsec": f"{d['psf_3arcsec']:.3f}",
                    "duree_calendaire_4deg2_ans_400h": f"{tot / om.H_OMM_SENS:.3g}" if c1 else ""})
    v4.write(OUT / "pn_M31.csv", old + new)
    print("->", OUT)


if __name__ == "__main__":
    main()
