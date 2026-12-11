"""
Concept C1, version 3 : EM de C1 dépendant de λ ; bande [O III] 5007 (+Hβ) ;
deux niches [O III] (Cygnus Loop [O III]+Hβ, PN du halo de M31).

    python niches/c1/run_c1_v3.py

Tout le reste comme en v2 (run_c1_v2.py, réutilisé). L'ETC n'est pas modifié.
Sorties dans niches/c1/v3/ :
  figure1_inputs.csv, niches_C1.csv, c1_v3_detail.csv, em_c1.csv
"""

import contextlib
import csv
import io
import sys
import warnings
from pathlib import Path

import numpy as np
import astropy.units as u
from astropy.constants import h, c
from scipy.special import j1

HERE = Path(__file__).resolve().parent
OUT = HERE / "v3"
OUT.mkdir(exist_ok=True)
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
import compare_niches_v2 as cv  # noqa: E402
import run_c1_v2 as v2  # noqa: E402
from etc import sitelle  # noqa: E402
from etc.sky import SkySpectrum  # noqa: E402
from etc.common import crop_to_bandwidth  # noqa: E402

AIRMASS, SITES = v2.AIRMASS, v2.SITES
HOURS_PER_YEAR = v2.HOURS_PER_YEAR
POINTING_S, LASER_S = v2.POINTING_S, v2.LASER_S

# ----------------------------------------------------------------------
# EM de C1 (λ en nm)
# ----------------------------------------------------------------------
PV_REF = dict(M=1 / 60, SR=1 / 30, T=1 / 30)


def em_c1(lam_nm, pv_m=PV_REF["M"], pv_sr=PV_REF["SR"], pv_t=PV_REF["T"], terms=False):
    lam = np.asarray(lam_nm, float)
    V = lambda pv: (pv * 632.8 / 4) ** 2                                   # nm²
    s2 = 2 * (36 * V(pv_m) + 4 * V(pv_sr) * np.cos(np.deg2rad(30)) ** 2 + V(pv_t))
    t4rt = sitelle.curve("4RT", lam * u.nm)
    jit = (1 - 2 * np.pi**2 * 16.0**2 / lam**2) ** 2
    wf = np.exp(-2 * np.pi**2 * s2 / lam**2)
    x = 2 * np.pi * 0.011 * (0.25 / 206265) / (lam * 1e-9)
    orth = 2 * j1(x) / x
    em = t4rt * jit * wf * orth
    if terms:
        return dict(t4RT=t4rt, gigue=jit, front_onde=wf, orthogonalite=orth, EM=em, sigma_nm=np.sqrt(s2))
    return em


GRID_NM = np.linspace(360.0, 960.0, 1201)


def em_curve(pv_m):
    return {"lambda_nm": GRID_NM.tolist(), "ME": em_c1(GRID_NM, pv_m).tolist()}


# ----------------------------------------------------------------------
# Sites : comme v2 ; ciel rouge identique, ciel bleu ajouté.
# Extinction : k(λ) = k_R x k_MK(λ) / k_MK(656,3) (courbe de Mauna Kea d'ORB).
# ----------------------------------------------------------------------
CROPS = {"red": (6400, 6900), "blue": (4700, 5200)}


def site_sky(site, crop):
    with contextlib.redirect_stdout(io.StringIO()), warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = SkySpectrum.dark()
        lines = s.components["airglow_lines"]
        cont = s.flux - lines
        s = s._clone(flux=lines + SITES[site]["cont"] * cont).to_energy_flux()
    lo, hi = CROPS[crop]
    return crop_to_bandwidth(s, (lo * u.AA, hi * u.AA))


K_RATIO_OIII = float(sitelle.curve("atm_ext_MAUNA_KEA", 500.7 * u.nm)
                     / sitelle.curve("atm_ext_MAUNA_KEA", 656.3 * u.nm))


def extinction(site, band):
    k = SITES[site]["kR"] * (K_RATIO_OIII if band == "blue" else 1.0)
    return 10 ** (-0.4 * k * AIRMASS)


# ----------------------------------------------------------------------
# Niches : les 6 de v2 (critère rouge) + 2 niches [O III]
# ----------------------------------------------------------------------
E5007 = (h * c / (5006.84 * u.AA)).to_value(u.erg)
SR_PER_ARCSEC2 = (1 * u.arcsec**2).to_value(u.sr)


def m5007_to_rayleigh(m, elem=3.0):
    """[O III] d'une source ponctuelle de magnitude m5007, étalé sur un élément elem x elem."""
    F = 10 ** (-0.4 * (m + 13.74))                                   # erg/s/cm²
    phot = F / elem**2 / SR_PER_ARCSEC2 / E5007                      # ph/s/cm²/sr
    return phot * 4 * np.pi / 1e6


M5007_REF = 23.0
OIII_NICHES = {
    "cyg_oiii": dict(name="7. Cygnus Loop [O III]+Hβ (chocs)", area_deg2=7.5, Ha_R=20, v_kms=500,
                     ratios={"OIII": 1.0, "Hb": 0.3}, band="blue"),
    "m31pn": dict(name="8. PN du halo de M31", area_deg2=50.0, Ha_R=m5007_to_rayleigh(M5007_REF),
                  v_kms=600, ratios={"OIII": 1.0, "Hb": 0.1}, band="blue", point=True),
}
SENS_PN = {f"m5007={m:g}": dict(OIII_NICHES["m31pn"], Ha_R=m5007_to_rayleigh(m)) for m in (22.0, 25.0)}

RED_VARIANT = dict(v2.VARIANT)                       # lines=red : Hα, [NII], [SII]
BLUE_VARIANT = dict(v2.VARIANT, lines="all")         # bande Hβ+[O III], critère [O III] seul


def niche_setup(nk, n):
    if n.get("band") == "blue":
        return BLUE_VARIANT, ["OIII"], "blue"
    return RED_VARIANT, list(cv.requirements(n, RED_VARIANT)), "red"


# ----------------------------------------------------------------------
# Instruments
# ----------------------------------------------------------------------
def sitelle_spec(area):
    d = v2.sitelle_spec(area)
    d["filters"]["SN2"] = {"band_AA": [4820, 5130], "order": 6, "step_nm": 1680.0, "R": 5000.0,
                           "R_ref_AA": 5006.84, "groups": ["Hb", "OIII"]}
    return d


def c1_spec(tvar="nominale", pv_m=PV_REF["M"]):
    d = v2.c1_spec(tvar)
    d.pop("modulation_efficiency")
    d["modulation_efficiency_curve"] = em_curve(pv_m)
    return d


def t_point(spec, n, sc, variant, crit):
    best = None
    for mode in spec.get("modes", [None]):
        det = cv.make_detector(spec, mode)
        cubes = []
        for cb in cv.fts_cubes(spec, n, variant, sc):
            sel = {k: v for k, v in cb[1].items() if k in crit}
            if sel:
                cubes.append((cb[0], sel) + tuple(cb[2:]))
        res = [cv.fts_cube_time(spec, det, cb, 3.0, variant, sc) for cb in cubes]
        pose = sum(r["T"] for r in res)
        frais = sum(r["ovh"] + LASER_S + spec.get("overhead_per_cube_s", 0) for r in res) + POINTING_S
        out = dict(pose_s=pose, frais_s=frais, total_s=pose + frais,
                   cubes=" + ".join(cb[0] for cb in cubes),
                   lim="; ".join(cv.LABEL.get(r["lim"], r["lim"]) for r in res),
                   mode={"em": "EM (F²=2)", "pc": "comptage (F²=1)", None: "CCD"}[mode],
                   n_pas=" ".join(str(r["n_steps"]) for r in res),
                   R=" ; ".join(f"{k}={v:.0f}" for r in res for k, v in r["R"].items()),
                   notes=", ".join(sorted(set().union(*[r["flags"] for r in res]))))
        if best is None or out["total_s"] < best["total_s"]:
            best = out
    return best


def em_at_lines(inst, crit, pv_m=PV_REF["M"]):
    out = []
    for k in crit:
        lams = [l / 10 for l, _ in cv.LINE_COMPONENTS[k]]
        if inst == "C1":
            e = np.mean(em_c1(np.array(lams), pv_m))
        elif inst == "SITELLE":
            e = np.mean(sitelle.modulation_efficiency(np.array(lams) * u.nm))
        else:
            e = 0.90
        out.append(f"{cv.LABEL[k]}={e:.3f}".replace(".", ","))
    return " ; ".join(out)


CASES = [
    ("SITELLE", "SITELLE", "sombre", "ORB (Calar Alto 3,5 m)", sitelle_spec(7.5), "principal", None),
    ("SITELLE_CFHT", "SITELLE", "sombre", "ORB (CFHT 3,6 m)", sitelle_spec(8.2), "principal", None),
    ("THESEE", "THESEE", "OMM", "globale 0,35", v2.thesee_spec(), "principal", None),
]
for site in ("OMM", "sombre"):
    for tv in ("nominale", "optimisée"):
        CASES.append(("C1_x1", "C1", site, tv, c1_spec(tv), "principal", PV_REF["M"]))
    for pv in (1 / 40, 1 / 24):
        CASES.append(("C1_x1", "C1", site, "nominale", c1_spec("nominale", pv),
                      f"PV_M=1/{1 / pv:.0f}", pv))


def main():
    # contrôle de l'EM
    em_rows = []
    for pv in (PV_REF["M"], 1 / 40, 1 / 24):
        for lam in (486.13, 495.89, 500.68, 654.8, 656.28, 658.35, 671.64, 673.08):
            t = em_c1(np.array([lam]), pv, terms=True)
            em_rows.append(dict(PV_M=f"1/{1 / pv:.0f}", lambda_nm=lam,
                                **{k: float(v[0]) if np.ndim(v) else float(v) for k, v in t.items()},
                                EM_SITELLE=float(sitelle.modulation_efficiency(lam * u.nm))))
    with open(OUT / "em_c1.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(em_rows[0]))
        w.writeheader()
        for r in em_rows:
            w.writerow({k: (f"{v:.4f}" if isinstance(v, float) else v) for k, v in r.items()})
    print("EM_C1(656,28) =", float(em_c1(656.28)), " EM_C1(500,68) =", float(em_c1(500.68)))

    skies_ = {(s, b): site_sky(s, b) for s in SITES for b in CROPS}
    niches = dict(cv.NICHES, **OIII_NICHES)
    jobs = [(nk, n, "principal_niche") for nk, n in niches.items()]
    jobs += [("m31pn", n, k) for k, n in SENS_PN.items()]
    detail = []
    for nk, n, ncase in jobs:
        variant, crit, band = niche_setup(nk, n)
        for name, inst, site, tvar, spec, case, pv in CASES:
            if ncase != "principal_niche" and case != "principal":
                continue
            nn = dict(n, Ha_R=n["Ha_R"] * extinction(site, band))   # extinction : source seulement
            sc = cv.Scene(nn, skies_[(site, band)])
            r = t_point(spec, nn, sc, variant, crit)
            nf = v2.n_fields(n["area_deg2"], spec["field_arcmin"])
            cas = case if ncase == "principal_niche" else ncase
            detail.append(dict(cas=cas, niche_key=nk, niche=n["name"], instrument=name, site=site,
                               variante_transmission=tvar, champ_arcmin=spec["field_arcmin"],
                               n_champs=nf, EM_raies=em_at_lines(inst, crit, pv or PV_REF["M"]), **r))
            print(f"{cas:12s} {nk:8s} {name:12s} {site:7s} {tvar:24s} t={r['total_s']/3600:8.3f} h "
                  f"[{r['cubes']}: {r['lim']}] {r['mode']} pas={r['n_pas']} {r['notes']}", flush=True)
    with open(OUT / "c1_v3_detail.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(detail[0]))
        w.writeheader()
        for d in detail:
            w.writerow({k: (f"{v:.5g}" if isinstance(v, float) else v) for k, v in d.items()})

    main_ = [d for d in detail if d["cas"] == "principal"]
    out = []
    for nk, n in niches.items():
        _, crit, _ = niche_setup(nk, n)
        crit_s = ", ".join(cv.LABEL[k] for k in crit)
        ref = next(d for d in main_ if d["niche_key"] == nk and d["instrument"] == "SITELLE")
        ref_tot = ref["total_s"] * ref["n_champs"] / 3600
        for d in [x for x in main_ if x["niche_key"] == nk]:
            for units, iname in ((1, d["instrument"]), (4, "C1_x4")):
                if units == 4 and d["instrument"] != "C1_x1":
                    continue
                tp = d["total_s"] / 3600 / units
                tot = tp * d["n_champs"]
                out.append({"niche": n["name"], "instrument": iname, "site": d["site"],
                            "variante_transmission": d["variante_transmission"],
                            "raies_critere": crit_s, "EM_raies_critere": d["EM_raies"],
                            "raie_limitante": d["lim"], "t_point_h": f"{tp:.4g}",
                            "n_champs": d["n_champs"], "temps_total_h": f"{tot:.4g}",
                            "duree_calendaire_ans": f"{tot / HOURS_PER_YEAR[iname]:.3g}",
                            "rapport_temps_SITELLE": f"{tot / ref_tot:.3g}",
                            "mode_detecteur": d["mode"]})
    with open(OUT / "niches_C1.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    f1 = []
    for d in [x for x in main_ if x["niche_key"] == "w4w5"]:
        for units, iname in ((1, d["instrument"]), (4, "C1_x4")):
            if units == 4 and d["instrument"] != "C1_x1":
                continue
            f1.append({"instrument": iname, "champ_arcmin": d["champ_arcmin"],
                       "t_point_h": f"{d['total_s'] / 3600 / units:.4g}",
                       "heures_par_an": f"{HOURS_PER_YEAR[iname]:g}",
                       "site": d["site"], "variante_transmission": d["variante_transmission"],
                       "EM_raies_critere": d["EM_raies"]})
    with open(OUT / "figure1_inputs.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(f1[0]))
        w.writeheader()
        w.writerows(f1)
    print("->", OUT)


if __name__ == "__main__":
    main()
