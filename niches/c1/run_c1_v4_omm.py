"""
Complément v4 : C1 à l'OMM (premières années), ciel OMM simplifié.

    python niches/c1/run_c1_v4_omm.py      (après run_c1_v4.py)

Ne relance pas les autres cas de la v4. Calcule :
  - C1 x1 OMM nominale, EM de référence, niches 1 à 9 et PN (niche 10) ;
  - C1 x1 OMM nominale, PV_M = 1/24, niches 1, 2, 7 et 10 ;
  - THÉSÉE sous le même ciel OMM (comparaison directe) ;
  - PN : fraction de PSF dans 3″ (1,8″ à l'OMM, 1,2″ au site sombre), donc
    aussi C1 sombre et SITELLE (sombre) recalculés pour la niche 10.
Puis met à jour niches_C1.csv, figure1_inputs.csv et pn_M31.csv de niches/c1/v4/
(les anciennes lignes OMM sont renommées « OMM (ciel initial v4) »).
"""

import contextlib
import csv
import io
import sys
import warnings
from pathlib import Path

import numpy as np
from scipy.special import erf
import astropy.units as u

HERE = Path(__file__).resolve().parent
OUT = HERE / "v4"
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
import compare_niches_v2 as cv  # noqa: E402
import run_c1_v2 as v2  # noqa: E402
import run_c1_v3 as v3  # noqa: E402
import run_c1_v4 as v4  # noqa: E402
from etc.sky import SkySpectrum  # noqa: E402
from etc.common import crop_to_bandwidth  # noqa: E402

OMM = {"red": dict(cont=1.41, k=0.15), "blue": dict(cont=1.6, k=0.22)}
AIRMASS_OMM = 1.3
H_OMM, H_OMM_SENS = 600.0, 400.0
SEEING = {"OMM": 1.8, "sombre": 1.2}
OLD_OMM = "OMM (ciel initial v4)"


def psf_fraction(fwhm, box=3.0):
    """Fraction du flux d'une gaussienne de FWHM donnée dans un carré box x box centré."""
    s = fwhm / (2 * np.sqrt(2 * np.log(2)))
    return erf(box / 2 / (s * np.sqrt(2))) ** 2


def omm_sky(band):
    with contextlib.redirect_stdout(io.StringIO()), warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = SkySpectrum.dark()
        lines = s.components["airglow_lines"]
        s = s._clone(flux=lines + OMM[band]["cont"] * (s.flux - lines)).to_energy_flux()
    lo, hi = v3.CROPS[band]
    return crop_to_bandwidth(s, (lo * u.AA, hi * u.AA))


def observed_omm(n, band):
    av = 0.0 if n["cube"] == "rouge" else n["A_V"]
    kha = v4.ccm89(v4.LAM_KEY["Ha"])
    atm = 10 ** (-0.4 * OMM[band]["k"] * AIRMASS_OMM)
    r = {k: v * 10 ** (-0.4 * av * (v4.ccm89(v4.LAM_KEY[k]) - kha)) * atm for k, v in n["ratios"].items()}
    return dict(n, ratios=r)


def pn_niche(m, site):
    n = v4.pn_niche(m)
    return dict(n, Ha_R=n["Ha_R"] * psf_fraction(SEEING[site]))


SKY = {}


def run(nk, n, name, inst, tvar, spec, pv, cas, site="OMM"):
    variant, crit, band = v4.setup(n)
    if site == "OMM":
        SKY.setdefault(("OMM", band), omm_sky(band))
        nn, sky = observed_omm(n, band), SKY[("OMM", band)]
    else:                                   # site sombre, comme run_c1_v4
        SKY.setdefault((site, band), v3.site_sky(site, band))
        nn, sky = v4.observed(n, site, 0.0 if n["cube"] == "rouge" else None), SKY[(site, band)]
    r = v3.t_point(spec, nn, cv.Scene(nn, sky), variant, crit)
    nf = v2.n_fields(n["area_deg2"], spec["field_arcmin"])
    d = dict(cas=cas, niche_key=nk, niche=n["name"], cube=n["cube"], instrument=name, site=site,
             variante_transmission=tvar, n_champs=nf, champ_arcmin=spec["field_arcmin"],
             raies_critere=", ".join(cv.LABEL[k] for k in crit),
             EM_raies_critere=v4.em_at(inst, crit, pv or v3.PV_REF["M"]), **r)
    print(f"{cas:10s} {nk:8s} {name:8s} {site:7s} {tvar:22s} t={r['total_s']/3600:9.3f} h "
          f"[{r['lim']}] {r['mode']} {r['notes']}", flush=True)
    return d


C1_OMM = ("C1_x1", "C1", "nominale", v3.c1_spec("nominale"), v3.PV_REF["M"], "OMM 1re phase")
C1_OMM24 = ("C1_x1", "C1", "PV_M=1/24", v3.c1_spec("nominale", 1 / 24), 1 / 24, "OMM PV_M=1/24")
TH_OMM = ("THESEE", "THESEE", "globale 0,35", v2.thesee_spec(), None, "OMM 1re phase")
PN_SOMBRE = [("C1_x1", "C1", "nominale", v3.c1_spec("nominale"), v3.PV_REF["M"], "PN seeing"),
             ("SITELLE", "SITELLE", "ORB (Calar Alto 3,5 m)", v4.sitelle_spec(7.5), None, "PN seeing")]
PESSIMISTE = {"cygnus", "w4w5", "cyg_v"}


def main():
    print("fraction PSF dans 3″ :", {s: round(psf_fraction(f), 4) for s, f in SEEING.items()})
    det = []
    for nk, n in v4.NICHES.items():
        for c in (C1_OMM, TH_OMM) + ((C1_OMM24,) if nk in PESSIMISTE else ()):
            det.append(run(nk, n, *c))
    pn = []
    for m in v4.PN_MAGS:
        for c in (C1_OMM, C1_OMM24, TH_OMM):
            d = run("m31pn", pn_niche(m, "OMM"), *c)
            d["m5007"], d["psf_3arcsec"] = m, psf_fraction(SEEING["OMM"])
            pn.append(d)
        for c in PN_SOMBRE:
            d = run("m31pn", pn_niche(m, "sombre"), *c, site="sombre")
            d["m5007"], d["psf_3arcsec"] = m, psf_fraction(SEEING["sombre"])
            pn.append(d)
    v4.write(OUT / "c1_v4_omm_detail.csv", det + pn)

    # ---------- niches_C1.csv : anciennes lignes OMM renommées, nouvelles ajoutées
    rows = list(csv.DictReader(open(OUT / "niches_C1.csv", encoding="utf-8")))
    for r in rows:
        if r["site"] == "OMM":
            r["site"] = OLD_OMM
        r.setdefault("duree_calendaire_ans_400h", "")
    ref = {r["niche"]: float(r["temps_total_h"]) for r in rows if r["instrument"] == "SITELLE"}
    for d in det:
        tp = d["total_s"] / 3600
        tot = tp * d["n_champs"]
        h = H_OMM if d["instrument"] == "C1_x1" else HOURS_PER_YEAR["THESEE"]
        rows.append({"niche": d["niche"], "instrument": d["instrument"], "site": "OMM",
                     "variante_transmission": d["variante_transmission"] + (" (ciel OMM 1re phase)" if d["instrument"] == "THESEE" else ""),
                     "cube": d["cube"], "A_V": 0.0 if d["cube"] == "rouge" else v4.NICHES[d["niche_key"]]["A_V"],
                     "raies_critere": d["raies_critere"], "raie_limitante": d["lim"],
                     "EM_raies_critere": d["EM_raies_critere"], "t_point_h": f"{tp:.4g}",
                     "n_champs": d["n_champs"], "temps_total_h": f"{tot:.4g}",
                     "duree_calendaire_ans": f"{tot / h:.3g}",
                     "rapport_temps_SITELLE": f"{tot / ref[d['niche']]:.3g}",
                     "mode_detecteur": d["mode"],
                     "duree_calendaire_ans_400h": f"{tot / H_OMM_SENS:.3g}" if d["instrument"] == "C1_x1" else ""})
    v4.write(OUT / "niches_C1.csv", rows)

    # ---------- figure1_inputs.csv : + C1 x1 OMM (W4/W5 rouge, 600 h/an)
    f1 = list(csv.DictReader(open(OUT / "figure1_inputs.csv", encoding="utf-8")))
    for r in f1:
        if r["site"] == "OMM":
            r["site"] = OLD_OMM
    d = next(x for x in det if x["niche_key"] == "w4w5" and x["cas"] == "OMM 1re phase" and x["instrument"] == "C1_x1")
    f1.append({"instrument": "C1_x1", "champ_arcmin": 37, "t_point_h": f"{d['total_s'] / 3600:.4g}",
               "heures_par_an": f"{H_OMM:g}", "site": "OMM", "variante_transmission": "nominale",
               "reference": "premières années (OMM)"})
    v4.write(OUT / "figure1_inputs.csv", f1)

    # ---------- pn_M31.csv : refait avec la fraction de PSF (OMM et site sombre)
    old = list(csv.DictReader(open(OUT / "pn_M31.csv", encoding="utf-8")))
    keep = [r for r in old if not (r["instrument"] in ("C1_x1", "SITELLE") and r["site"] == "sombre"
                                   and r["variante_transmission"] in ("nominale", "ORB (Calar Alto 3,5 m)"))]
    for r in keep:
        if r["site"] == "OMM":
            r["site"] = OLD_OMM
        r.setdefault("psf_3arcsec", "1 (non comptée)")
    out = []
    for d in pn:
        tp = d["total_s"] / 3600
        tot = tp * d["n_champs"]
        h = (H_OMM if d["site"] == "OMM" else 800.0) if d["instrument"] == "C1_x1" else HOURS_PER_YEAR[d["instrument"]]
        out.append({"m5007": d["m5007"], "instrument": d["instrument"], "site": d["site"],
                    "variante_transmission": d["variante_transmission"],
                    "OIII_R_equivalent_3arcsec": f"{v3.m5007_to_rayleigh(d['m5007']):.3g}",
                    "t_point_h": f"{tp:.4g}", "pose_h": f"{d['pose_s'] / 3600:.4g}",
                    "n_champs_4deg2": d["n_champs"], "temps_4deg2_h": f"{tot:.4g}",
                    "duree_calendaire_4deg2_ans": f"{tot / h:.3g}", "mode_detecteur": d["mode"],
                    "notes": d["notes"], "psf_3arcsec": f"{d['psf_3arcsec']:.3f}",
                    "duree_calendaire_4deg2_ans_400h": f"{tot / H_OMM_SENS:.3g}" if (d["instrument"] == "C1_x1" and d["site"] == "OMM") else ""})
    v4.write(OUT / "pn_M31.csv", out + keep)
    print("->", OUT)


HOURS_PER_YEAR = v2.HOURS_PER_YEAR

if __name__ == "__main__":
    main()
