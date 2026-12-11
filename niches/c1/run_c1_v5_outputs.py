"""
Mise en forme des résultats v5 (après run_c1_v5.py) :
niches_C1.csv, figure1_inputs.csv, pn_M31.csv (formats de la v4) dans
niches/c1/v5/, et tableaux de synthèse imprimés pour ECARTS_C1.md.

    python niches/c1/run_c1_v5_outputs.py
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "v5"
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
import run_c1_v3 as v3  # noqa: E402
import run_c1_v4 as v4  # noqa: E402

H_YEAR = {("SITELLE", None): 160.0, ("SITELLE_CFHT", None): 160.0, ("THESEE", None): 280.0,
          ("C1_x1", "sombre"): 800.0, ("C1_x1", "OMM"): 600.0}


def hy(inst, site):
    if inst == "C1_x1":
        return H_YEAR[("C1_x1", "sombre" if site == "sombre" else "OMM")]
    return H_YEAR[(inst, None)]


def read(name):
    return list(csv.DictReader(open(OUT / name, encoding="utf-8")))


def f(x, d=3):
    try:
        return f"{float(x):.{d}g}"
    except (TypeError, ValueError):
        return x


def main():
    det = read("c1_v5_detail.csv")
    sit = read("sitelle_v5_controle.csv")
    main_ = [r for r in det if r["cas"] == "principal"]

    # ---------------- SITELLE : contrôle v4
    ref4 = {(r["instrument"], r["niche_key"], r.get("m5007") or ""): r
            for r in csv.DictReader(open(HERE / "v4" / "c1_v4_detail.csv", encoding="utf-8"))
            if r["cas"] == "principal" and r["instrument"].startswith("SITELLE")}
    for r in csv.DictReader(open(HERE / "v4" / "c1_v4_omm_detail.csv", encoding="utf-8")):
        if r["cas"] == "PN seeing" and r["instrument"] == "SITELLE":
            ref4[("SITELLE", "m31pn", r["m5007"])] = r
    print("## Contrôle 7 : SITELLE v5 / v4 (t_point)")
    worst = 0
    for r in sit:
        k = (r["instrument"], r["niche_key"], r.get("m5007") or "")
        k = (k[0], k[1], f"{float(k[2]):g}" if k[2] else "")
        r4 = next((v for kk, v in ref4.items() if kk[0] == k[0] and kk[1] == k[1]
                   and (f"{float(kk[2]):g}" if kk[2] else "") == k[2]), None)
        if r4:
            q = float(r["total_s"]) / float(r4["total_s"])
            worst = max(worst, abs(q - 1))
            if abs(q - 1) > 1e-3:
                print("  écart", k, f"{q:.5f}")
    print(f"  écart max |v5/v4 - 1| = {worst:.2e}\n")

    # ---------------- niches_C1.csv
    sit_main = [r for r in sit if r["niche_key"] != "m31pn"]
    ref_tot = {r["niche"]: float(r["total_s"]) / 3600 * int(r["n_champs"])
               for r in sit_main if r["instrument"] == "SITELLE"}
    rows = []
    for r in sit_main + [r for r in main_ if r["niche_key"] != "m31pn"]:
        tp = float(r["total_s"]) / 3600
        tot = tp * int(r["n_champs"])
        site = r["site"]
        c1omm = r["instrument"] == "C1_x1" and site.startswith("OMM")
        rows.append(dict(
            niche=r["niche"], instrument=r["instrument"], site=site,
            variante_transmission=r["variante_transmission"], cube=r["cube"], A_V=r["A_V"],
            raies_critere=r["raies_critere"], raie_limitante=r["lim"],
            EM_raies_critere=r["EM_raies_critere"], t_point_h=f"{tp:.4g}", n_champs=r["n_champs"],
            temps_total_h=f"{tot:.4g}", duree_calendaire_ans=f"{tot / hy(r['instrument'], site):.3g}",
            rapport_temps_SITELLE=f"{tot / ref_tot[r['niche']]:.3g}", mode_detecteur=r["mode"],
            duree_calendaire_ans_400h=f"{tot / 400:.3g}" if c1omm else "",
            mode_observation="pas à pas (SITELLE)" if r["instrument"].startswith("SITELLE") else "balayage continu",
            N_nuits_par_pointe=r.get("N_nuits_par_pointe", ""), nuits_totales=r.get("nuits_totales", ""),
            ratio_v5_v4=f(r.get("ratio_v5_v4", "")), notes=r.get("notes", "")))
    v4.write(OUT / "niches_C1.csv", rows)

    # ---------------- figure1_inputs.csv (W4/W5 rouge)
    f1 = []
    for r in sit_main:
        if r["niche_key"] == "w4w5":
            f1.append(dict(instrument=r["instrument"], champ_arcmin=11, t_point_h=f"{float(r['total_s']) / 3600:.4g}",
                           heures_par_an="160", site="sombre", variante_transmission=r["variante_transmission"],
                           reference="oui", mode_observation="pas à pas"))
    labels = {"C1_sombre_nom": "oui", "C1_sombre_opt": "non", "C1_OMM_ref": "premières années (OMM référence)",
              "C1_OMM_zen": "premières années (OMM zénith)", "TH_OMM_ref": "oui", "TH_OMM_zen": "non"}
    for r in main_:
        if r["niche_key"] == "w4w5":
            f1.append(dict(instrument=r["instrument"], champ_arcmin=r["champ_arcmin"],
                           t_point_h=f"{float(r['total_s']) / 3600:.4g}",
                           heures_par_an=f"{hy(r['instrument'], r['site']):g}", site=r["site"],
                           variante_transmission=r["variante_transmission"], reference=labels[r["inst_key"]],
                           mode_observation="balayage continu"))
    v4.write(OUT / "figure1_inputs.csv", f1)

    # ---------------- pn_M31.csv
    pn = []
    for r in [x for x in sit if x["niche_key"] == "m31pn"] + [x for x in main_ if x["niche_key"] == "m31pn"]:
        m = float(r["m5007"])
        tp = float(r["total_s"]) / 3600
        nf = int(r["n_champs"])
        site = r["site"]
        c1omm = r["instrument"] == "C1_x1" and site.startswith("OMM")
        pn.append(dict(m5007=m, instrument=r["instrument"], site=site,
                       variante_transmission=r["variante_transmission"],
                       OIII_R_equivalent_3arcsec=f"{v3.m5007_to_rayleigh(m):.3g}", t_point_h=f"{tp:.4g}",
                       pose_h=f"{float(r['pose_s']) / 3600:.4g}", n_champs_4deg2=nf,
                       temps_4deg2_h=f"{tp * nf:.4g}",
                       duree_calendaire_4deg2_ans=f"{tp * nf / hy(r['instrument'], site):.3g}",
                       mode_detecteur=r["mode"], notes=r.get("notes", ""),
                       psf_3arcsec=f(r.get("psf_3arcsec") or 0.994),
                       duree_calendaire_4deg2_ans_400h=f"{tp * nf / 400:.3g}" if c1omm else "",
                       N_nuits_par_pointe=r.get("N_nuits_par_pointe", ""),
                       nuits_totales=r.get("nuits_totales", ""), ratio_v5_v4=f(r.get("ratio_v5_v4", ""))))
    v4.write(OUT / "pn_M31.csv", pn)

    # ---------------- tableaux pour ECARTS
    keys = ["C1_sombre_nom", "C1_sombre_opt", "C1_OMM_ref", "C1_OMM_zen", "TH_OMM_ref", "TH_OMM_zen"]
    by = {(r["inst_key"], r["niche_key"], r["m5007"]): r for r in main_}
    order = list(v4.NICHES) + ["m31pn"]
    print("## Ratios v5/v4 (t_point)")
    for nk in order:
        ms = sorted({r["m5007"] for r in main_ if r["niche_key"] == nk}, key=lambda s: float(s or 0))
        for m in ms:
            vals = [by.get((k, nk, m), {}).get("ratio_v5_v4", "") for k in keys]
            print(nk, m, " | ".join(f(v, 3) or "—" for v in vals))
    print("\n## Décomposition (C1 sombre nominale ; THÉSÉE OMM réf)")
    for k in ("C1_sombre_nom", "TH_OMM_ref"):
        for r in main_:
            if r["inst_key"] == k and r.get("ratio_v5_v4"):
                print(k, r["niche_key"], r["m5007"], *(f(r[c], 4) for c in (
                    "ratio_v5_v4", "ratio_pose_v5_v4", "terme_EM", "terme_comptage", "terme_residu",
                    "terme_cube_min", "terme_frais", "eff_PC", "eff_PC_v4", "x_trame", "x_v4_pixel_calcul",
                    "fps", "fps_v4", "surechantillonnage_s", "s_stock_eff", "T_cube_h", "N_nuits_par_pointe")))
    print("\n## Flux (contrôle 2) et régime")
    for r in main_:
        if r["niche_key"] != "m31pn":
            print(r["inst_key"], r["niche_key"], f(r["e_s_pix_cam"]), f(r["x_trame"]), f(r["x_trame_ZPD"]),
                  f(r["eff_PC"]), f(r["fps"]), f(r["surechantillonnage_s"]), f(r["T_cube_h"]), r["notes"])
    print("\n## Drapeaux")
    for r in det:
        if r["notes"].replace("large_programme", "").strip(", "):
            print(r["cas"], r["inst_key"], r["niche_key"], r["m5007"], r["notes"])
    print("\n## ρ (temps total / SITELLE Calar Alto)")
    for r in rows:
        if r["instrument"] != "SITELLE":
            print(r["niche"][:28], r["instrument"], r["site"], r["variante_transmission"], r["rapport_temps_SITELLE"],
                  r["duree_calendaire_ans"])
    print("\n## Variantes")
    base = {(r["inst_key"], r["niche_key"]): r for r in main_}
    for r in det:
        if r["cas"] not in ("principal", "réf. mode EM"):
            b = base[(r["inst_key"], r["niche_key"])]
            print(r["cas"], r["inst_key"], r["niche_key"], f(float(r["total_s"]) / float(b["total_s"]), 4),
                  f(r["fps"]), f(r["x_trame"]), f(r["eff_PC"]), f(r["T_cube_h"]), r["N_nuits_par_pointe"], r["notes"])
    print("\n## Mode EM (référence) / comptage")
    for r in det:
        if r["cas"] == "réf. mode EM":
            b = base[(r["inst_key"], r["niche_key"])]
            print(r["inst_key"], r["niche_key"], f(float(r["pose_s"]) / float(b["pose_s"]), 4))


if __name__ == "__main__":
    main()
