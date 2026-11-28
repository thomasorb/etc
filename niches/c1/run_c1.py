"""
Concept C1 (iFTS compact sur CDK700) : entrées de la figure 1 et tableau par niche.

    python niches/c1/run_c1.py

Réutilise niches/compare_niches_v2.py et les modules de l'ETC (branche
etc-verif) sans modifier l'ETC. Sorties dans niches/c1/ :
  figure1_inputs.csv, niches_C1.csv, ECARTS_C1.md (écrit à part), etc_C1.zip
Tous les calculs détaillés (cas principal et sensibilités) : c1_detail.csv
"""

import csv
import sys
from pathlib import Path

import numpy as np
import astropy.units as u

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import compare_niches_v2 as cv  # noqa: E402
from etc import skies  # noqa: E402
from etc.interferogram import FWHM_SINC_COEFF  # noqa: E402

# ----------------------------------------------------------------------
# Conventions et paramètres
# ----------------------------------------------------------------------
# R donné à Hα avec la convention de l'énoncé (« SN3 à R = 5000 : ~280 pas »)
# : MPD = R / (2 σ_Hα). L'ETC définit R = λ / FWHM du sinc, d'où R_ETC = R / 1,2067.
R_CONV = 1.0 / FWHM_SINC_COEFF
VARIANT = {"lines": "red", "sii": "sum", "measure": "fisher", "sky": "paranal"}
POINTING_S, LASER_S = 120.0, 120.0
HOURS_PER_YEAR = {"SITELLE": 160.0, "THESEE": 280.0, "C1_x1": 800.0, "C1_x4": 800.0}

# SITELLE SN3 : n = floor(σmin / (σmax - σmin)), δx = (n+1) λmin / 2 (énoncé)
SN3 = (6470.0, 6850.0)
n_sn3 = int(np.floor((1e8 / SN3[1]) / (1e8 / SN3[0] - 1e8 / SN3[1])))
step_sn3 = (n_sn3 + 1) * SN3[0] / 10 / 2  # nm


def sitelle(ovh_step=3.25, cfht=False):
    d = dict(label="SITELLE", kind="stepscan", area_m2=8.2, transmission="orb",
             pixel_arcsec=0.32, cameras=2, detector={"name": "ccd", "read_noise": 3.5},
             overhead_per_step_s=ovh_step, field_arcmin=11, zpd_fraction=0.0, off_axis_deg=0.0,
             filters={"SN3": {"band_AA": list(SN3), "order": n_sn3, "step_nm": step_sn3,
                              "R": 5000 * R_CONV, "R_ref_AA": 6562.8, "groups": ["HaNII", "SII"]}})
    if cfht:  # réglages de l'ETC du CFHT : ordre 8, 2943 nm x cos 15,35°, R FWHM, ZPD 20 %, 4,1 s/pas
        d.update(zpd_fraction=0.2, off_axis_deg=15.35, overhead_per_step_s=4.1)
        d["filters"]["SN3"].update(order=8, step_nm=2943.0, R=5000.0)
    return d


def thesee():
    return dict(label="THESEE", kind="continuous", area_m2=1.764, transmission=0.35,
                modulation_efficiency=0.90, pixel_arcsec=0.70, cameras=2,
                detector={"name": "emccd"}, modes=["em", "pc"], frame_policy="optimal",
                R=3500 * R_CONV, order=0, overhead_per_cube_s=0.0, field_arcmin=12)


def c1(em=0.72):
    return dict(label="C1_x1", kind="continuous", area_m2=np.pi / 4 * 0.70**2 * (1 - 0.47**2),
                transmission=0.33, modulation_efficiency=em,
                pixel_arcsec=37 * 60 / 1024, cameras=2, detector={"name": "emccd"},
                modes=["em", "pc"], frame_policy="optimal", R=3500 * R_CONV, order=0,
                overhead_per_cube_s=0.0, field_arcmin=37)


def t_point(spec, n, sc, elem=3.0):
    """Temps par champ (s) : pose + frais ; meilleur des modes ; raie limitante."""
    best = None
    for mode in spec.get("modes", [None]):
        det = cv.make_detector(spec, mode)
        cubes = cv.fts_cubes(spec, n, VARIANT, sc)
        res = [cv.fts_cube_time(spec, det, cb, elem, VARIANT, sc) for cb in cubes]
        pose = sum(r["T"] for r in res)
        frais = sum(r["ovh"] + LASER_S + spec.get("overhead_per_cube_s", 0) for r in res) + POINTING_S
        lim = "; ".join(cv.LABEL.get(r["lim"], r["lim"]) for r in res)
        out = dict(pose_s=pose, frais_s=frais, total_s=pose + frais, lim=lim,
                   mode={"em": "EM (F²=2)", "pc": "comptage (F²=1)", None: "CCD"}[mode],
                   n_pas=" ".join(str(r["n_steps"]) for r in res),
                   R=" ; ".join(f"{k}={v:.0f}" for r in res for k, v in r["R"].items()),
                   notes=", ".join(sorted(set().union(*[r["flags"] for r in res]))))
        if best is None or out["total_s"] < best["total_s"]:
            best = out
    return best


def n_fields(area_deg2, field_arcmin):
    return max(1, int(np.ceil(area_deg2 / (field_arcmin / 60) ** 2 - 1e-9)))


def main():
    sky = skies.sky("paranal", crop=(6400 * u.AA, 6900 * u.AA))
    cases = {
        "principal": dict(SITELLE=sitelle(), THESEE=thesee(), C1=c1()),
        "EM=0,60": dict(C1=c1(0.60)),
        "EM=0,80": dict(C1=c1(0.80)),
        "SITELLE 3,8 s/pas": dict(SITELLE=sitelle(3.8)),
        "SITELLE réglages ETC CFHT": dict(SITELLE=sitelle(cfht=True)),
    }
    detail = []
    for cname, insts in cases.items():
        for nk, n in cv.NICHES.items():
            sc = cv.Scene(n, sky)
            for iname, spec in insts.items():
                r = t_point(spec, n, sc)
                nf = n_fields(n["area_deg2"], spec["field_arcmin"])
                detail.append(dict(cas=cname, niche_key=nk, niche=n["name"], instrument=iname,
                                   champ_arcmin=spec["field_arcmin"], n_champs=nf, **r))
                print(f"{cname:26s} {nk:7s} {iname:7s} t={r['total_s']/3600:8.2f} h "
                      f"(pose {r['pose_s']/3600:.2f}) [{r['lim']}] {r['mode']} pas={r['n_pas']} {r['notes']}",
                      flush=True)
    with open(HERE / "c1_detail.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(detail[0]))
        w.writeheader()
        for d in detail:
            w.writerow({k: (f"{v:.5g}" if isinstance(v, float) else v) for k, v in d.items()})

    main_rows = {(d["niche_key"], d["instrument"]): d for d in detail if d["cas"] == "principal"}

    # ---------------- Fichier 2 : niches_C1.csv
    out = []
    for nk, n in cv.NICHES.items():
        req = cv.requirements(n, VARIANT)
        crit = ", ".join(cv.LABEL[k] for k in req)
        s = main_rows[(nk, "SITELLE")]
        s_tot = s["total_s"] * s["n_champs"]
        for iname in ("SITELLE", "THESEE", "C1_x1", "C1_x4"):
            d = main_rows[(nk, "C1" if iname.startswith("C1") else iname)]
            units = 4 if iname == "C1_x4" else 1
            tp = d["total_s"] / 3600
            tot_h = tp * d["n_champs"] / units
            out.append({"niche": n["name"], "instrument": iname, "raies_critere": crit,
                        "raie_limitante": d["lim"], "t_point_h": f"{tp / units:.4g}",
                        "n_champs": d["n_champs"], "temps_total_h": f"{tot_h:.4g}",
                        "duree_calendaire_ans": f"{tot_h / HOURS_PER_YEAR[iname]:.3g}",
                        "rapport_temps_SITELLE": f"{tot_h / (s_tot / 3600):.3g}",
                        "mode_detecteur": d["mode"]})
    with open(HERE / "niches_C1.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)

    # ---------------- Fichier 1 : figure1_inputs.csv (niche de référence)
    ref = "w4w5"
    f1 = []
    for iname in ("SITELLE", "THESEE", "C1_x1", "C1_x4"):
        d = main_rows[(ref, "C1" if iname.startswith("C1") else iname)]
        units = 4 if iname == "C1_x4" else 1
        f1.append({"instrument": iname, "champ_arcmin": d["champ_arcmin"],
                   "t_point_h": f"{d['total_s'] / 3600 / units:.4g}",
                   "heures_par_an": f"{HOURS_PER_YEAR[iname]:g}"})
    with open(HERE / "figure1_inputs.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["instrument", "champ_arcmin", "t_point_h", "heures_par_an"])
        w.writeheader()
        w.writerows(f1)
    print("->", HERE)


if __name__ == "__main__":
    main()
