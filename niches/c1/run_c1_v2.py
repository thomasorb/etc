"""
Concept C1, version 2 : conventions R = λ/FWHM, sites, transmission terme par terme.

    python niches/c1/run_c1_v2.py

Réutilise niches/compare_niches_v2.py et les modules de l'ETC (etc-verif) ;
l'ETC n'est pas modifié. Sorties dans niches/c1/v2/ :
  figure1_inputs.csv, niches_C1.csv, c1_v2_detail.csv, chaine_transmission.csv
"""

import contextlib
import csv
import io
import sys
import warnings
from pathlib import Path

import numpy as np
import astropy.units as u

HERE = Path(__file__).resolve().parent
OUT = HERE / "v2"
OUT.mkdir(exist_ok=True)
sys.path.insert(0, str(HERE.parent))
import compare_niches_v2 as cv  # noqa: E402
from etc import sitelle  # noqa: E402
from etc.sky import SkySpectrum  # noqa: E402
from etc.common import crop_to_bandwidth  # noqa: E402

VARIANT = {"lines": "red", "sii": "sum", "measure": "fisher"}
POINTING_S, LASER_S = 120.0, 120.0
AIRMASS = 1.2
HOURS_PER_YEAR = {"SITELLE": 160.0, "SITELLE_CFHT": 160.0, "THESEE": 280.0, "C1_x1": 800.0, "C1_x4": 800.0}
HA = 656.28 * u.nm

# ----------------------------------------------------------------------
# Sites : continuum de Paranal x facteur, raies d'airglow inchangées ;
# extinction grise k_R à masse d'air 1,2 appliquée à la source seulement.
# 'airglow_lines' = colonne SkyCalc flux_ael (raies d'émission) ; noms
# corrigés dans etc/sky.py le 2026-11-28.
# ----------------------------------------------------------------------
SITES = {"sombre": dict(cont=0.89, kR=0.08), "OMM": dict(cont=1.41, kR=0.15)}


def site_sky(site):
    with contextlib.redirect_stdout(io.StringIO()), warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = SkySpectrum.dark()
        lines = s.components["airglow_lines"]              # flux_ael : raies d'airglow
        cont = s.flux - lines                               # tout le reste : continuum
        s = s._clone(flux=lines + SITES[site]["cont"] * cont).to_energy_flux()
    return crop_to_bandwidth(s, (6400 * u.AA, 6900 * u.AA))


def extinction(site):
    return 10 ** (-0.4 * SITES[site]["kR"] * AIRMASS)


# ----------------------------------------------------------------------
# Transmissions (sans atmosphère : l'extinction est appliquée à la source)
# ----------------------------------------------------------------------
def c1_transmission(variant):
    def t(lam):
        if variant == "nominale":
            tel = sitelle.curve("mirror_CFHT", lam) ** 3 * 0.96
            opt = sitelle.curve("optics_SN3", lam) * 0.94
        else:  # traitements optimisés
            tel = np.full(np.shape(u.Quantity(lam).value), 0.97**3 * 0.96)
            opt = sitelle.curve("optics_SN3", lam) * 1.00
        return tel * opt * 0.90
    return t


def sitelle_spec(area):
    return dict(label="SITELLE", kind="stepscan", area_m2=area, transmission="orb",
                pixel_arcsec=0.32, cameras=2, detector={"name": "ccd", "read_noise": 3.5},
                overhead_per_step_s=4.1, field_arcmin=11, zpd_fraction=0.2, off_axis_deg=15.35,
                filters={"SN3": {"band_AA": [6470, 6850], "order": 8, "step_nm": 2943.0,
                                 "R": 5000.0, "R_ref_AA": 6562.8, "groups": ["HaNII", "SII"]}})


def thesee_spec():
    return dict(label="THESEE", kind="continuous", area_m2=1.764, transmission=0.35,
                modulation_efficiency=0.90, pixel_arcsec=0.70, cameras=2,
                detector={"name": "emccd"}, modes=["em", "pc"], frame_policy="optimal",
                R=3500.0, order=0, overhead_per_cube_s=0.0, field_arcmin=12)


def c1_spec(tvar="nominale", em=0.72):
    return dict(label="C1_x1", kind="continuous", area_m2=np.pi / 4 * 0.70**2 * (1 - 0.47**2),
                transmission=c1_transmission(tvar), modulation_efficiency=em,
                pixel_arcsec=37 * 60 / 1024, cameras=2, detector={"name": "emccd"},
                modes=["em", "pc"], frame_policy="optimal", R=3500.0, order=0,
                overhead_per_cube_s=0.0, field_arcmin=37)


def t_point(spec, n, sc):
    best = None
    for mode in spec.get("modes", [None]):
        det = cv.make_detector(spec, mode)
        cubes = cv.fts_cubes(spec, n, VARIANT, sc)
        res = [cv.fts_cube_time(spec, det, cb, 3.0, VARIANT, sc) for cb in cubes]
        pose = sum(r["T"] for r in res)
        frais = sum(r["ovh"] + LASER_S + spec.get("overhead_per_cube_s", 0) for r in res) + POINTING_S
        out = dict(pose_s=pose, frais_s=frais, total_s=pose + frais,
                   lim="; ".join(cv.LABEL.get(r["lim"], r["lim"]) for r in res),
                   mode={"em": "EM (F²=2)", "pc": "comptage (F²=1)", None: "CCD"}[mode],
                   n_pas=" ".join(str(r["n_steps"]) for r in res),
                   R=" ; ".join(f"{k}={v:.0f}" for r in res for k, v in r["R"].items()),
                   notes=", ".join(sorted(set().union(*[r["flags"] for r in res]))))
        if best is None or out["total_s"] < best["total_s"]:
            best = out
    return best


def n_fields(area_deg2, field_arcmin):
    return max(1, int(np.ceil(area_deg2 / (field_arcmin / 60) ** 2 - 1e-9)))


# (nom, instrument, site, variante de transmission, spec, cas)
CASES = [
    ("SITELLE", "SITELLE", "sombre", "ORB (Calar Alto 3,5 m)", sitelle_spec(7.5), "principal"),
    ("SITELLE_CFHT", "SITELLE", "sombre", "ORB (CFHT 3,6 m)", sitelle_spec(8.2), "principal"),
    ("THESEE", "THESEE", "OMM", "globale 0,35", thesee_spec(), "principal"),
]
for site in ("OMM", "sombre"):
    for tv in ("nominale", "optimisée"):
        CASES.append(("C1_x1", "C1", site, tv, c1_spec(tv), "principal"))
    for em in (0.60, 0.80):
        CASES.append(("C1_x1", "C1", site, "nominale", c1_spec("nominale", em), f"EM={em:.2f}".replace(".", ",")))


def chain_table():
    """Transmission non modulée et modulée à Hα, terme par terme."""
    lam = HA
    rows = []
    mir = float(sitelle.curve("mirror_CFHT", lam))
    opt = float(sitelle.curve("optics_SN3", lam))
    filt = float(sitelle.curve("filter_SN3", lam))
    qe = float(0.5 * (sitelle.curve("QE_cam1", lam) + sitelle.curve("QE_cam2", lam)))
    me_s = float(sitelle.modulation_efficiency(lam))
    t_s = mir**2 * opt * filt * qe
    rows.append(dict(instrument="SITELLE", terme=f"miroir²={mir**2:.3f} ; optique={opt:.3f} ; filtre SN3={filt:.3f} ; QE={qe:.3f}",
                     non_modulee=t_s, EM=me_s, modulee=t_s * me_s))
    for tv in ("nominale", "optimisée"):
        tel = mir**3 * 0.96 if tv == "nominale" else 0.97**3 * 0.96
        o = opt * (0.94 if tv == "nominale" else 1.0)
        t_c = tel * o * 0.90
        rows.append(dict(instrument=f"C1 ({tv})", terme=f"télescope={tel:.3f} ; optique={o:.3f} ; filtre=1 (créneau) ; QE=0,900",
                         non_modulee=t_c, EM=0.72, modulee=t_c * 0.72))
    rows.append(dict(instrument="THESEE", terme="globale 0,35 (non détaillée)", non_modulee=0.35, EM=0.90,
                     modulee=0.35 * 0.90))
    for site in SITES:
        rows.append(dict(instrument=f"atmosphère, site {site}", terme=f"10^(-0,4 x {SITES[site]['kR']} x {AIRMASS})",
                         non_modulee=extinction(site), EM="", modulee=""))
    return rows


def main():
    skies_ = {s: site_sky(s) for s in SITES}
    detail = []
    for nk, n in cv.NICHES.items():
        for name, inst, site, tvar, spec, case in CASES:
            nn = dict(n, Ha_R=n["Ha_R"] * extinction(site))   # extinction : source seulement
            sc = cv.Scene(nn, skies_[site])
            r = t_point(spec, nn, sc)
            nf = n_fields(n["area_deg2"], spec["field_arcmin"])
            detail.append(dict(cas=case, niche_key=nk, niche=n["name"], instrument=name, site=site,
                               variante_transmission=tvar, champ_arcmin=spec["field_arcmin"],
                               n_champs=nf, **r))
            print(f"{case:9s} {nk:7s} {name:12s} {site:7s} {tvar:24s} t={r['total_s']/3600:8.2f} h "
                  f"[{r['lim']}] {r['mode']} pas={r['n_pas']} {r['notes']}", flush=True)
    with open(OUT / "c1_v2_detail.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(detail[0]))
        w.writeheader()
        for d in detail:
            w.writerow({k: (f"{v:.5g}" if isinstance(v, float) else v) for k, v in d.items()})
    with open(OUT / "chaine_transmission.csv", "w", newline="") as fh:
        rows = chain_table()
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{v:.4f}" if isinstance(v, float) else v) for k, v in r.items()})

    main_ = [d for d in detail if d["cas"] == "principal"]
    out = []
    for nk, n in cv.NICHES.items():
        crit = ", ".join(cv.LABEL[k] for k in cv.requirements(n, VARIANT))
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
                            "raies_critere": crit, "raie_limitante": d["lim"],
                            "t_point_h": f"{tp:.4g}", "n_champs": d["n_champs"],
                            "temps_total_h": f"{tot:.4g}",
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
                       "site": d["site"], "variante_transmission": d["variante_transmission"]})
    with open(OUT / "figure1_inputs.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(f1[0]))
        w.writeheader()
        w.writerows(f1)
    print("->", OUT)


if __name__ == "__main__":
    main()
