"""
Concept C1, version 4 (remplace v2 et v3) : cubes rouge et vert séparés,
extinction de Cardelli par niche en différentiel à partir de Hα (brillances observées), EM de C1 dépendant de λ, PN du halo de M31.

    python niches/c1/run_c1_v4.py

Réutilise run_c1_v2.py, run_c1_v3.py et compare_niches_v2.py ; l'ETC n'est pas modifié.
Sorties dans niches/c1/v4/ :
  figure1_inputs.csv, niches_C1.csv, pn_M31.csv, c1_v4_detail.csv, em.csv
"""

import csv
import sys
from pathlib import Path

import numpy as np
import astropy.units as u

HERE = Path(__file__).resolve().parent
OUT = HERE / "v4"
OUT.mkdir(exist_ok=True)
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
import compare_niches_v2 as cv  # noqa: E402
import run_c1_v2 as v2  # noqa: E402
import run_c1_v3 as v3  # noqa: E402
from etc import sitelle  # noqa: E402

AIRMASS, SITES, HOURS_PER_YEAR = v2.AIRMASS, v2.SITES, v2.HOURS_PER_YEAR
em_c1, PV_REF = v3.em_c1, v3.PV_REF
LAM_KEY = {k: comps[0][0] for k, comps in cv.LINE_COMPONENTS.items()}   # Å


# ----------------------------------------------------------------------
# Extinction : Cardelli, Clayton & Mathis (1989), domaine optique, R_V = 3,1
# ----------------------------------------------------------------------
def ccm89(lam_AA, Rv=3.1):
    y = 1e4 / np.asarray(lam_AA, float) - 1.82
    a = (1 + 0.17699 * y - 0.50447 * y**2 - 0.02427 * y**3 + 0.72085 * y**4
         + 0.01979 * y**5 - 0.77530 * y**6 + 0.32999 * y**7)
    b = (1.41338 * y + 2.28305 * y**2 + 1.07233 * y**3 - 5.38434 * y**4
         - 0.62251 * y**5 + 5.30260 * y**6 - 2.09002 * y**7)
    return a + b / Rv                                                    # A_λ / A_V


def k_atm(site, lam_AA):
    """k(λ) = k_R x k_MK(λ)/k_MK(656,3 nm) (forme de la courbe de Mauna Kea d'ORB)."""
    r = sitelle.curve("atm_ext_MAUNA_KEA", lam_AA / 10 * u.nm) / sitelle.curve("atm_ext_MAUNA_KEA", 656.3 * u.nm)
    return SITES[site]["kR"] * float(r)


def source_factor(lam_AA, av, site):
    return 10 ** (-0.4 * (av * ccm89(lam_AA) + k_atm(site, lam_AA) * AIRMASS))


# ----------------------------------------------------------------------
# Niches. Brillances et rapports = valeurs intrinsèques (avant extinction).
# ----------------------------------------------------------------------
N = cv.NICHES
NICHES = {
    "cygnus": dict(N["cygnus"], A_V=0.3, cube="rouge"),
    "w4w5":   dict(N["w4w5"], A_V=3.0, cube="rouge"),
    "n6888":  dict(N["n6888"], A_V=1.5, cube="rouge"),
    "m33":    dict(N["m33"], A_V=0.3, cube="rouge"),
    "n891":   dict(N["n891"], A_V=0.5, cube="rouge"),
    "virgo":  dict(N["virgo"], A_V=0.1, cube="rouge"),
    "cyg_v":  dict(name="7. Cygnus Loop, cube vert (chocs)", area_deg2=N["cygnus"]["area_deg2"],
                   Ha_R=N["cygnus"]["Ha_R"], v_kms=N["cygnus"]["v_kms"],
                   ratios={"Hb": 0.34, "OIII": 1.85}, A_V=0.3, cube="vert", crit=["OIII", "Hb"]),
    "m33_v":  dict(name="8. Régions HII de M33, cube vert", area_deg2=N["m33"]["area_deg2"],
                   Ha_R=N["m33"]["Ha_R"], v_kms=N["m33"]["v_kms"],
                   ratios={"Hb": 1 / 2.86, "OIII": 1.5 / 2.86}, A_V=0.3, cube="vert", crit=["Hb"],
                   mesure=["OIII"]),
    "w4w5_v": dict(name="9. W4/W5, cube vert", area_deg2=N["w4w5"]["area_deg2"],
                   Ha_R=N["w4w5"]["Ha_R"], v_kms=N["w4w5"]["v_kms"],
                   ratios={"Hb": 1 / 2.86, "OIII": N["w4w5"]["ratios"]["OIII"]}, A_V=3.0, cube="vert",
                   crit=["Hb"]),
}
PAIRS = {"Cygnus Loop": ("cygnus", "cyg_v"), "M33": ("m33", "m33_v"), "W4/W5": ("w4w5", "w4w5_v")}

PN_AREA, PN_AV, PN_MAGS = 4.0, 0.0, np.arange(23.0, 26.01, 0.5)


def pn_niche(m):
    return dict(name=f"10. PN du halo de M31 (m5007 = {m:g})", area_deg2=PN_AREA,
                Ha_R=v3.m5007_to_rayleigh(m), v_kms=600,
                ratios={"OIII": 1.0, "Hb": 0.3 / 2.86}, A_V=PN_AV, cube="vert", crit=["OIII"])


def setup(n):
    if n["cube"] == "vert":
        return dict(v2.VARIANT, lines="all"), n["crit"], "blue"
    return dict(v2.VARIANT), list(cv.requirements(n, v2.VARIANT)), "red"


def observed(n, site, av=None):
    """Brillances OBSERVÉES (Hα mesuré, déjà éteint) : A_V seulement en différentiel
    par rapport à Hα, F(raie) = F(Hα) x rapport intrinsèque x 10^(-0,4 A_V [k(λ) - k(Hα)]).
    L'extinction atmosphérique (masse d'air 1,2) reste appliquée à chaque raie de la source."""
    av = n["A_V"] if av is None else av
    kha = ccm89(LAM_KEY["Ha"])
    r = {k: v * 10 ** (-0.4 * av * (ccm89(LAM_KEY[k]) - kha))
         * 10 ** (-0.4 * k_atm(site, LAM_KEY[k]) * AIRMASS) for k, v in n["ratios"].items()}
    return dict(n, ratios=r)


# ----------------------------------------------------------------------
# Instruments
# ----------------------------------------------------------------------
def sitelle_spec(area, R_sn2=1000.0):
    d = v2.sitelle_spec(area)
    d["filters"]["SN2"] = {"band_AA": [4820, 5130], "order": 6, "step_nm": 1680.0, "R": R_sn2,
                           "R_ref_AA": 5006.84, "groups": ["Hb", "OIII"]}
    return d


C1_REF = ("sombre", "nominale")
CASES = [  # (nom, instrument, site, variante, spec, cas, PV_M)
    ("SITELLE", "SITELLE", "sombre", "ORB (Calar Alto 3,5 m)", sitelle_spec(7.5), "principal", None),
    ("SITELLE_CFHT", "SITELLE", "sombre", "ORB (CFHT 3,6 m)", sitelle_spec(8.2), "principal", None),
    ("THESEE", "THESEE", "OMM", "globale 0,35", v2.thesee_spec(), "principal", None),
]
for site in ("sombre", "OMM"):
    for tv in ("nominale", "optimisée"):
        CASES.append(("C1_x1", "C1", site, tv, v3.c1_spec(tv), "principal", PV_REF["M"]))
for pv in (1 / 40, 1 / 24):
    CASES.append(("C1_x1", "C1", "sombre", "nominale", v3.c1_spec("nominale", pv), f"PV_M=1/{1 / pv:.0f}", pv))
SENS_SN2 = ("SITELLE", "SITELLE", "sombre", "ORB, SN2 à R = 5000", sitelle_spec(7.5, 5000.0), "SN2 R=5000", None)
AV0_INST = {"SITELLE", "THESEE"}                 # + C1 sombre nominale


def em_at(inst, keys, pv):
    out = []
    for k in keys:
        lams = np.array([l / 10 for l, _ in cv.LINE_COMPONENTS[k]])
        if inst == "C1":
            e = np.mean(em_c1(lams, pv))
        elif inst == "SITELLE":
            e = np.mean(sitelle.modulation_efficiency(lams * u.nm))
        else:
            e = 0.90
        out.append(f"{cv.LABEL[k]}={e:.3f}".replace(".", ","))
    return " ; ".join(out)


SKIES = {}


def run(nk, n, case_row, av=None, cas=None):
    name, inst, site, tvar, spec, case, pv = case_row
    variant, crit, band = setup(n)
    if (site, band) not in SKIES:
        SKIES[(site, band)] = v3.site_sky(site, band)
    if av is None and n["cube"] == "rouge":
        av = 0.0          # niches rouges : cas A_V = 0 retenu (demande du 2026-11-28)
    nn = observed(n, site, av)
    sc = cv.Scene(nn, SKIES[(site, band)])
    r = v3.t_point(spec, nn, sc, variant, crit)
    extra = {}
    for k in n.get("mesure", []):                # raie mesurée sans critère : temps pour SNR 5 seule
        rk = v3.t_point(spec, nn, sc, variant, [k])
        extra = dict(raie_mesuree=cv.LABEL[k], t_pose_raie_mesuree_s=rk["pose_s"],
                     snr_raie_mesuree_approx=5 * np.sqrt(r["pose_s"] / rk["pose_s"]))
    nf = v2.n_fields(n["area_deg2"], spec["field_arcmin"])
    d = dict(cas=cas or case, niche_key=nk, niche=n["name"], cube=n["cube"], A_V=n["A_V"] if av is None else av,
             instrument=name, site=site, variante_transmission=tvar, champ_arcmin=spec["field_arcmin"],
             n_champs=nf, raies_critere=", ".join(cv.LABEL[k] for k in crit),
             EM_raies_critere=em_at(inst, crit, pv or PV_REF["M"]), **r, **extra)
    print(f"{d['cas']:11s} {nk:8s} {name:12s} {site:7s} {tvar:24s} AV={d['A_V']:<4g} t={r['total_s']/3600:9.3f} h "
          f"[{r['cubes']}: {r['lim']}] {r['mode']} pas={r['n_pas']} {r['notes']}", flush=True)
    return d


def write(path, rows):
    keys = []
    for r in rows:
        keys += [k for k in r if k not in keys]
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{v:.5g}" if isinstance(v, (float, np.floating)) else v) for k, v in r.items()})


def main():
    # EM aux raies demandées
    em_rows = []
    for lab, lam in (("Hβ", 486.13), ("[OIII]5007", 500.68), ("Hα", 656.28), ("[SII]6731", 673.08)):
        row = dict(raie=lab, lambda_nm=lam, EM_SITELLE=float(sitelle.modulation_efficiency(lam * u.nm)))
        for pv in (1 / 60, 1 / 40, 1 / 24):
            row[f"EM_C1_PV_M=1/{1 / pv:.0f}"] = float(em_c1(np.array([lam]), pv)[0])
        em_rows.append(row)
    write(OUT / "em.csv", em_rows)

    detail = []
    for nk, n in NICHES.items():
        for row in CASES:
            detail.append(run(nk, n, row))
        if n["cube"] == "vert":
            detail.append(run(nk, n, SENS_SN2))
        for row in CASES:          # sensibilité : SITELLE, THÉSÉE, C1 sombre nominale
            if row[5] == "principal" and (row[0] in AV0_INST or (row[1] == "C1" and row[2:4] == C1_REF)):
                if n["cube"] == "rouge":   # différentiel de Hα vers [N II], [S II]
                    detail.append(run(nk, n, row, av=n["A_V"], cas="A_V différentiel"))
                else:
                    detail.append(run(nk, n, row, av=0.0, cas="A_V=0"))
    pn = []
    for m in PN_MAGS:
        for row in CASES + [SENS_SN2]:
            if row[5] in ("principal", "SN2 R=5000"):
                d = run("m31pn", pn_niche(m), row, cas=row[5])
                d["m5007"] = m
                pn.append(d)
    write(OUT / "c1_v4_detail.csv", detail + pn)

    # niches_C1.csv : cas principal, + C1 x4
    main_ = [d for d in detail if d["cas"] == "principal"]
    out = []
    for nk in NICHES:
        ref = next(d for d in main_ if d["niche_key"] == nk and d["instrument"] == "SITELLE")
        ref_tot = ref["total_s"] * ref["n_champs"] / 3600
        for d in [x for x in main_ if x["niche_key"] == nk]:
            for units, iname in ((1, d["instrument"]), (4, "C1_x4")):
                if units == 4 and d["instrument"] != "C1_x1":
                    continue
                tp = d["total_s"] / 3600 / units
                tot = tp * d["n_champs"]
                out.append({"niche": d["niche"], "instrument": iname, "site": d["site"],
                            "variante_transmission": d["variante_transmission"], "cube": d["cube"],
                            "A_V": d["A_V"], "raies_critere": d["raies_critere"],
                            "raie_limitante": d["lim"], "EM_raies_critere": d["EM_raies_critere"],
                            "t_point_h": f"{tp:.4g}", "n_champs": d["n_champs"],
                            "temps_total_h": f"{tot:.4g}",
                            "duree_calendaire_ans": f"{tot / HOURS_PER_YEAR[iname]:.3g}",
                            "rapport_temps_SITELLE": f"{tot / ref_tot:.3g}",
                            "mode_detecteur": d["mode"]})
    write(OUT / "niches_C1.csv", out)

    # figure1_inputs.csv : W4/W5, cube rouge (référence C1 : site sombre, nominale)
    f1 = []
    for d in [x for x in main_ if x["niche_key"] == "w4w5"]:
        for units, iname in ((1, d["instrument"]), (4, "C1_x4")):
            if units == 4 and d["instrument"] != "C1_x1":
                continue
            f1.append({"instrument": iname, "champ_arcmin": d["champ_arcmin"],
                       "t_point_h": f"{d['total_s'] / 3600 / units:.4g}",
                       "heures_par_an": f"{HOURS_PER_YEAR[iname]:g}", "site": d["site"],
                       "variante_transmission": d["variante_transmission"],
                       "reference": "oui" if d["instrument"] != "C1_x1" or (d["site"], d["variante_transmission"]) == C1_REF else "non"})
    write(OUT / "figure1_inputs.csv", f1)

    # pn_M31.csv
    rows = []
    for d in pn:
        for units, iname in ((1, d["instrument"]), (4, "C1_x4")):
            if units == 4 and d["instrument"] != "C1_x1":
                continue
            tp = d["total_s"] / 3600 / units
            tot = tp * d["n_champs"]
            rows.append({"m5007": d["m5007"], "instrument": iname, "site": d["site"],
                         "variante_transmission": d["variante_transmission"],
                         "OIII_R_equivalent_3arcsec": f"{v3.m5007_to_rayleigh(d['m5007']):.3g}",
                         "t_point_h": f"{tp:.4g}", "pose_h": f"{d['pose_s'] / 3600 / units:.4g}",
                         "n_champs_4deg2": d["n_champs"], "temps_4deg2_h": f"{tot:.4g}",
                         "duree_calendaire_4deg2_ans": f"{tot / HOURS_PER_YEAR[iname]:.3g}",
                         "mode_detecteur": d["mode"], "notes": d["notes"]})
    write(OUT / "pn_M31.csv", rows)
    print("->", OUT)


if __name__ == "__main__":
    main()
