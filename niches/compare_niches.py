"""
Vitesse de relevé par niche scientifique, calculée avec l'ETC (etc/), à
comparer au modèle simple (modele_niches_simple.py).

    python niches/compare_niches.py        (depuis la racine du dépôt)

L'ETC n'est PAS modifié : ce script l'importe.

Métrique : temps de pose total pour couvrir toute la cible avec SNR >= 5 sur
CHAQUE raie requise, dans un élément de 3" x 3" (puis 35,3").
  * Dans un cube, le temps de pose est celui de la raie limitante (max des
    temps pour atteindre SNR = 5 ; on ne somme pas les raies).
  * SITELLE seulement : un cube par filtre, les temps des cubes s'additionnent.
  Temps total = n_pointés x (pose par pointé + frais par cube x n_cubes)
  Durée calendaire = heures / (8 h x nuits par an)

Sorties (dans niches/) :
  niches_etc.csv           une ligne par (niche, instrument, élément, F²)
  niches_etc.{png,pdf}     figure deux panneaux (3" et 35")
  ecarts_etc_simple.csv    rapport ETC / modèle simple
  (avec --snr ajustement : mêmes noms suffixés _ajust)

    python niches/compare_niches.py --snr ajustement
"""

from __future__ import annotations

import contextlib
import csv
import io
import json
import sys
import warnings
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

import astropy.units as u  # noqa: E402
from astropy.constants import h, c  # noqa: E402

from etc.sky import SkySpectrum  # noqa: E402
from etc.emission import EmissionLineSpectrum  # noqa: E402
from etc.telescope import Telescope  # noqa: E402
from etc.spectrograph import Spectrograph  # noqa: E402
from etc.interferometer import Interferometer  # noqa: E402
from etc.detector import Detector  # noqa: E402
from etc.snr import line_snr_diff  # noqa: E402
from etc.common import crop_to_bandwidth, LAMBDA_HALPHA  # noqa: E402

SNR_GOAL = 5.0
C_KMS = 299792.458

# Mesure du SNR de raie :
#   fenetre    : etc.snr.line_snr_diff (somme sur +-1,5 FWHM, fond des flancs),
#                convention de l'ETC ;
#   ajustement : ajustement linéaire pondéré du profil instrumental de chaque
#                raie (sinc pour les FTS, gaussienne pour LVM) + un fond
#                constant, sur +-FIT_HALF_FWHM FWHM ; SNR tiré de la matrice
#                de covariance (borne de Fisher, profil et ciel supposés connus).
import argparse  # noqa: E402

_ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
_ap.add_argument("--snr", choices=["fenetre", "ajustement"], default="fenetre",
                 help="mesure du SNR de raie (défaut : fenetre, comme l'ETC)")
METHOD = _ap.parse_args().snr if __name__ == "__main__" else "fenetre"
SUFFIX = "" if METHOD == "fenetre" else "_ajust"
FIT_HALF_FWHM = 8.0

# ======================================================================
# Raies (Å, air, au repos). [SII] = doublet : SNR du doublet sommé.
# ======================================================================
LINE_COMPONENTS = {
    "Ha": [(6562.80, 1.0)],
    "NII": [(6583.45, 1.0)],
    "SII": [(6716.44, 0.58), (6730.82, 0.42)],   # 6716/6731 = 1,4 (basse densité)
    "OIII": [(5006.84, 1.0)],
    "Hb": [(4861.33, 1.0)],
    "OII": [(3727.40, 1.0)],                     # doublet 3726/3729 traité comme une raie
}
LINE_LABEL = {"Ha": "Hα", "NII": "[NII]6583", "SII": "[SII]6716+6731",
              "OIII": "[OIII]5007", "Hb": "Hβ", "OII": "[OII]3727"}
SIGMA_LINE = 20 * u.km / u.s  # largeur intrinsèque (non donnée : défaut de l'ETC)

# Groupes de raies (centre nm, étendue intrinsèque nm), comme le modèle simple
GROUPS = {"OII": (372.7, 0.3), "Hb": (486.1, 0.0), "OIII": (498.0, 4.8),
          "HaNII": (656.6, 3.6), "SII": (672.4, 1.44)}
LINE2GROUP = {"OII": "OII", "Hb": "Hb", "OIII": "OIII", "Ha": "HaNII",
              "NII": "HaNII", "SII": "SII"}

# ======================================================================
# Niches (spec)
# ======================================================================
NICHES = [
    dict(key="cygnus", name="1. Restes de SN (Cygnus Loop)",
         simple="1. Restes de supernova (Cygnus Loop)", area=7.5, Ha=20, v=500,
         ratios={"Ha": 1, "NII": 0.5, "SII": 0.6, "OIII": 1.0, "Hb": 0.3}),
    dict(key="w4w5", name="2. HII du nord (W4/W5)",
         simple="2. HII du nord (W4/W5)", area=3.0, Ha=50, v=300,
         ratios={"Ha": 1, "NII": 0.35, "SII": 0.15, "OIII": 0.5, "Hb": 0.3}),
    dict(key="n6888", name="3. Anneau WR (NGC 6888)",
         simple="3. Anneau WR (NGC 6888)", area=0.06, Ha=30, v=300,
         ratios={"Ha": 1, "NII": 1.0, "OIII": 0.5, "Hb": 0.3}),
    dict(key="m33", name="4. M33 entier",
         simple="4. M33 disque entier", area=0.8, Ha=10, v=300,
         ratios={"Ha": 1, "NII": 0.3, "SII": 0.3, "OIII": 0.5, "Hb": 0.3,
                 "OII": 1.0}),
    dict(key="n891", name="5. DIG extraplanaire (NGC 891)",
         simple="5. DIG extraplanaire (NGC 891)", area=0.05, Ha=3, v=300,
         ratios={"Ha": 1, "NII": 0.5, "SII": 0.4}),
    dict(key="virgo", name="6. Queues en amas (Virgo)",
         simple="6. Queues en amas (Virgo)", area=0.2, Ha=1, v=300,
         ratios={"Ha": 1, "NII": 0.4}),
]

ELEMENTS = [("3″", 3.0), ("35″", 35.3)]

# ======================================================================
# Détecteurs
# ======================================================================
DET_EM = Detector.hnu1024("gamma", gain=5000, photon_counting=False)  # F² = 2
DET_PC = Detector.hnu1024("gamma", gain=5000, photon_counting=True)   # F² = 1
DARK = DET_PC.dark_current
DET_CCD_SITELLE = Detector(bias_noise=3 * u.electron, dark_current=DARK)
DET_CCD_DSLM = Detector(bias_noise=4.5 * u.electron, dark_current=DARK,
                        frame_time=1800 * u.s)
# LVM : 3 e- par pixel, ~12 pixels (4 spatiaux x 3 spectraux) par bin de l'ETC
# (un bin = une FWHM), une lecture par pose de 900 s
DET_CCD_LVM = Detector(bias_noise=3 * np.sqrt(12) * u.electron,
                       dark_current=DARK, frame_time=900 * u.s)
EMCCD_MODES = [("2", DET_EM), ("1", DET_PC)]


def tel_area(D, obstruction):
    return np.pi / 4 * D**2 * (1 - obstruction**2)


def em_const(x):
    return lambda lam_nm: x


def em_compact(lam_nm):
    """Coins de cube : 0,45 à 372 nm, 0,62 à 486 nm, 0,77 à 656 nm."""
    return float(np.interp(lam_nm, [372, 486, 656], [0.45, 0.62, 0.77]))


SITELLE_FILTERS = {  # (lo Å, hi Å, R au centre, groupes)
    "SN1": (3630.0, 3860.0, 1000, ["OII"]),
    "SN2": (4820.0, 5130.0, 1000, ["Hb", "OIII"]),
    "SN3": (6470.0, 6850.0, 5000, ["HaNII", "SII"]),
}

FTS = [
    dict(key="SITELLE (CCD)", simple="SITELLE (CCD)", label="SITELLE, CCD (1,28″ binné 4×4)",
         A=8.2, eta=0.35, pix=1.28, EM=em_const(0.90), mode="seq",
         dets=[("1", DET_CCD_SITELLE)], field=11, ovh=900, nights=20),
    dict(key="SITELLE + EMCCD", simple="SITELLE + EMCCD", label="SITELLE + EMCCD, 3,5 m (0,32″)",
         A=7.5, eta=0.35, pix=0.32, EM=em_const(0.90), mode="seq",
         dets=EMCCD_MODES, field=11, ovh=300, nights=20),
    dict(key="THÉSÉE 12′", simple="THÉSÉE 12′", label="THÉSÉE 12′ (0,7″)",
         A=tel_area(1.6, 0.35), eta=0.35, pix=0.70, EM=em_const(0.90),
         mode="multi", R=5000, dets=EMCCD_MODES, field=12, ovh=300, nights=35),
    dict(key="THÉSÉE 6′", simple=None, label="THÉSÉE 6′ (0,7″)",
         A=tel_area(1.6, 0.35), eta=0.35, pix=0.70, EM=em_const(0.90),
         mode="multi", R=5000, dets=EMCCD_MODES, field=6, ovh=300, nights=35,
         same_as="THÉSÉE 12′"),
    dict(key="Compact B ×1", simple="Compact B ×1", label="iFTS compact B ×1 (1,7″)",
         A=tel_area(0.70, 0.47), eta=0.33, pix=1.70, EM=em_compact,
         mode="multi", R=5000, dets=EMCCD_MODES, field=29, ovh=300, nights=100),
]

# ======================================================================
# Ciel et scènes
# ======================================================================
with contextlib.redirect_stdout(io.StringIO()), warnings.catch_warnings():
    warnings.simplefilter("ignore")
    SKY = crop_to_bandwidth(SkySpectrum.dark().to_energy_flux(),
                            (3550 * u.AA, 7000 * u.AA))


def rayleigh_to_sb(R, lam_AA):
    """Brillance intégrée d'une raie de R rayleighs -> erg/s/cm²/arcsec²."""
    ph = R * 1e6 / (4 * np.pi) * u.ph / u.s / u.cm**2 / u.sr
    e = (h * c / (lam_AA * u.AA)).to(u.erg) / u.ph
    return (ph * e).to(u.erg / u.s / u.cm**2 / u.arcsec**2)


def niche_lines(n):
    """[(lambda Å, flux)] de toutes les raies de la niche (toutes présentes)."""
    out = []
    for key, ratio in n["ratios"].items():
        for lam, frac in LINE_COMPONENTS[key]:
            out.append((lam * u.AA, rayleigh_to_sb(n["Ha"] * ratio * frac, lam)))
    return out


def scenes(n):
    """(ciel + raies, ciel seul, {lambda: raie seule}) sur la grille du ciel."""
    lines = EmissionLineSpectrum.from_lines(SKY.wavelength, niche_lines(n),
                                            sigma_velocity=SIGMA_LINE)
    full = SKY._clone(flux=SKY.flux + lines.flux)
    comps = {}
    if METHOD == "ajustement":
        for lam, sb in niche_lines(n):
            one = EmissionLineSpectrum.from_lines(SKY.wavelength, [(lam, sb)],
                                                  sigma_velocity=SIGMA_LINE)
            comps[round(lam.to_value(u.AA), 2)] = SKY._clone(flux=one.flux)
    return full, SKY, comps


def line_snr_fit(obs, templates, fwhms, half=None):
    """SNR du flux total (somme des composantes) par ajustement linéaire.

    templates : spectres attendus de chaque composante seule (même grille).
    Modèle : obs - ciel = sum_i a_i p_i + b ; flux estimé = sum_i a_i L_i,
    L_i = électrons totaux de la composante i (somme de p_i sur la bande).
    """
    half = FIT_HALF_FWHM if half is None else half
    lam = obs.wavelength.to_value(u.AA)
    sig = obs.meta["noise"].to_value(u.electron)
    win = np.zeros(lam.shape, bool)
    P, L = [], []
    for tpl, fw in zip(templates, fwhms):
        p = tpl.flux.to_value(u.electron)
        lam0 = lam[np.argmax(p)]
        win |= np.abs(lam - lam0) <= half * fw
        P.append(p)
        L.append(p.sum())
    X = np.column_stack([p[win] for p in P] + [np.ones(win.sum())])
    wgt = 1.0 / sig[win] ** 2
    F = X.T @ (X * wgt[:, None])
    cov = np.linalg.inv(F)
    g = np.array(L + [0.0])
    return float(np.sum(L) / np.sqrt(g @ cov @ g))


def group_band_AA(g, v):
    """Bande étroite (Å) : étendue du groupe + 2 lambda v / c + 1 nm."""
    lam, span = GROUPS[g]
    w = span + 2 * lam * v / C_KMS + 1.0
    return (lam - w / 2) * 10, (lam + w / 2) * 10


def masked(spec, bands):
    lam = spec.wavelength.to_value(u.AA)
    m = np.zeros(lam.shape, bool)
    for lo, hi in bands:
        m |= (lam >= lo) & (lam <= hi)
    return spec._clone(flux=spec.flux * m)


# ======================================================================
# SNR et résolution en temps
# ======================================================================
def solve_time(f, t0=3600.0):
    """Temps t (s) tel que f(t)[0] = SNR_GOAL (sécante en log-log)."""
    t_prev, r_prev = t0, f(t0)
    t = t0 * (SNR_GOAL / r_prev[0]) ** 2
    r = f(t)
    for _ in range(15):
        if abs(r[0] / SNR_GOAL - 1) < 1e-3:
            break
        p = np.log(r[0] / r_prev[0]) / np.log(t / t_prev) if t != t_prev else 0.5
        p = float(np.clip(p, 0.3, 1.5))
        t_prev, r_prev = t, r
        t = t * (SNR_GOAL / r[0]) ** (1 / p)
        r = f(t)
    return t, r


def combine(results):
    """(SNR min, raie limitante, drapeaux) à partir de {raie: snr}."""
    snrs, flags = results
    lim = min(snrs, key=snrs.get)
    return snrs[lim], lim, flags, snrs


def fts_cube_snr(inst_kw, det, tel, sc, cont, req, emf, T, comps=None):
    """SNR de chaque raie requise dans un cube FTS (EM appliquée au signal)."""
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        ins = Interferometer(detector=det, **inst_kw)
        obs = ins.observe(sc, tel, T * u.s)
        obs_c = ins.observe(cont, tel, T * u.s) if METHOD == "fenetre" else None
    flags = {"PC λ>0,3"} if any("comptage" in str(x.message) for x in w) else set()
    snrs = {}
    if METHOD == "ajustement":
        for key in req:
            lams = [lam for lam, _ in LINE_COMPONENTS[key]]
            tpls = [ins.observe(comps[round(lam, 2)], tel, T * u.s) for lam in lams]
            fws = [ins.fwhm_at(lam * u.AA).to_value(u.AA) for lam in lams]
            snrs[key] = line_snr_fit(obs, tpls, fws) * emf(lams[0] / 10)
        return snrs, flags
    for key in req:
        sig = var = 0.0
        for lam, _ in LINE_COMPONENTS[key]:
            r = line_snr_diff(obs, obs_c, lam * u.AA, ins.fwhm_at(lam * u.AA))
            if r is None:
                raise RuntimeError(f"raie {key} hors de la bande {inst_kw['bandwidth']}")
            sig += r["signal"]
            var += r["noise"] ** 2
        lam_nm = LINE_COMPONENTS[key][0][0] / 10
        snrs[key] = sig * emf(lam_nm) / np.sqrt(var)
    return snrs, flags


def element_pixels(elem, pix):
    """Binning entier n et pixel effectif elem/n : l'élément vaut exactement
    elem x elem ; le pixel natif est ajusté (écart noté)."""
    n = max(1, int(round(elem / pix)))
    return n, elem / n


def fts_pointing(inst, det, n, sc_full, sc_cont, elem, comps=None):
    """Pose par pointé (s), n_cubes, raies limitantes, drapeaux."""
    tel = Telescope(collecting_area=inst["A"] * u.m**2, throughput=1.0)
    nb, pix_eff = element_pixels(elem, inst["pix"])
    req = list(n["ratios"])
    cubes = []
    if inst["mode"] == "seq":
        for fname, (lo, hi, R, gs) in SITELLE_FILTERS.items():
            sel = [k for k in req if LINE2GROUP[k] in gs]
            if not sel:
                continue
            band = (lo * u.AA, hi * u.AA)
            sc = crop_to_bandwidth(sc_full, band)
            co = crop_to_bandwidth(sc_cont, band)
            cp = {k: crop_to_bandwidth(v, band) for k, v in (comps or {}).items()
                  if lo <= k <= hi}
            R_ha = R * (0.5 * (lo + hi)) / LAMBDA_HALPHA.to_value(u.AA)
            cubes.append((fname, sel, sc, co, cp, dict(
                throughput=inst["eta"], R_halpha=R_ha, bandwidth=band,
                pixel_size=pix_eff * u.arcsec, binning=nb, order=None,
                zpd_fraction=0.0)))
    else:
        groups = sorted({LINE2GROUP[k] for k in req})
        bands = [group_band_AA(g, n["v"]) for g in groups]
        lo, hi = min(b[0] for b in bands), max(b[1] for b in bands)
        win = (lo * u.AA, hi * u.AA)
        sc = masked(crop_to_bandwidth(sc_full, win), bands)
        co = masked(crop_to_bandwidth(sc_cont, win), bands)
        cp = {k: masked(crop_to_bandwidth(v, win), bands)
              for k, v in (comps or {}).items() if lo <= k <= hi}
        cubes.append(("multi", req, sc, co, cp, dict(
            throughput=inst["eta"], R_halpha=inst["R"], bandwidth=win,
            pixel_size=pix_eff * u.arcsec, binning=nb, order=None,
            zpd_fraction=0.0)))

    t_tot, limits, flags = 0.0, [], set()
    for fname, sel, sc, co, cp, kw in cubes:
        def f(T):
            snrs, fl = fts_cube_snr(kw, det, tel, sc, co, sel, inst["EM"], T, cp)
            return combine((snrs, fl))
        T, (_, lim, fl, _) = solve_time(f)
        t_tot += T
        flags |= fl
        limits.append(LINE_LABEL[lim] if fname == "multi" else f"{fname}:{LINE_LABEL[lim]}")
    return t_tot, len(cubes), "; ".join(limits), flags, nb, pix_eff


def lvm_pointing(n, sc_full, sc_cont, comps=None):
    elem_side = np.sqrt(np.pi) / 2 * 35.3  # carré de même aire que la fibre
    tel = Telescope(collecting_area=tel_area(0.161, 0) * u.m**2, throughput=1.0)
    req = list(n["ratios"])

    def f(T):
        T_pose = max(T, 900.0)
        snrs = {}
        for key in req:
            if METHOD == "ajustement":
                lams = [lam for lam, _ in LINE_COMPONENTS[key]]
                band = ((min(lams) - 80) * u.AA, (max(lams) + 80) * u.AA)
                ins = Spectrograph(throughput=0.25, R_halpha=4000, bandwidth=band,
                                   pixel_size=elem_side * u.arcsec,
                                   detector=DET_CCD_LVM)
                obs = ins.observe(crop_to_bandwidth(sc_full, band), tel, T * u.s)
                tpls = [ins.observe(crop_to_bandwidth(comps[round(lam, 2)], band),
                                    tel, T * u.s) for lam in lams]
                fws = [ins.fwhm_at(lam * u.AA).to_value(u.AA) for lam in lams]
                snrs[key] = line_snr_fit(obs, tpls, fws)
                continue
            sig = var = 0.0
            for lam, _ in LINE_COMPONENTS[key]:
                band = ((lam - 80) * u.AA, (lam + 80) * u.AA)
                ins = Spectrograph(throughput=0.25, R_halpha=4000, bandwidth=band,
                                   pixel_size=elem_side * u.arcsec,
                                   detector=DET_CCD_LVM)
                sc = crop_to_bandwidth(sc_full, band)
                co = crop_to_bandwidth(sc_cont, band)
                obs = ins.observe(sc, tel, T * u.s)
                obs_c = ins.observe(co, tel, T * u.s)
                r = line_snr_diff(obs, obs_c, lam * u.AA, ins.fwhm_at(lam * u.AA))
                sig += r["signal"]
                var += r["noise"] ** 2
            snrs[key] = sig / np.sqrt(var)
        return combine((snrs, set()))

    T, (_, lim, _, _) = solve_time(f)
    return max(T, 900.0), LINE_LABEL[lim]


# Dragonfly « équivalent » : on suppose un filtre de 0,8 nm pour CHAQUE raie
# requise (le vrai DSLM n'a que Hα, [NII]6583, [OIII]5007). Les 40 objectifs
# observent un filtre à la fois : les poses des filtres s'additionnent
# (comme les cubes de SITELLE), avec des frais par filtre.
DSLM_FILTER_AA = 8.0
DSLM_OVH_S = 300.0  # par filtre et par pointé (valeur du modèle simple)


def band_electrons(spec, lo, hi, area_m2, eta, omega, T):
    s = crop_to_bandwidth(spec, (lo * u.AA, hi * u.AA))
    dl = np.diff(s.pixel_edges())
    E = (s.flux * omega * u.arcsec**2 * area_m2 * u.m**2 * eta * dl * T * u.s
         / (h * c / s.wavelength)).decompose().value
    return float(np.sum(E))


def dslm_filter(key):
    """(lo, hi) Å : 0,8 nm centré sur la raie ; pour un doublet ([SII]),
    un seul filtre couvrant les deux composantes (étendue + 0,8 nm)."""
    lams = [lam for lam, _ in LINE_COMPONENTS[key]]
    return min(lams) - DSLM_FILTER_AA / 2, max(lams) + DSLM_FILTER_AA / 2


def dslm_pointing(n, sc_full, sc_cont, elem):
    """Pose par pointé (somme des filtres, s), nombre de filtres, raie la plus
    longue."""
    a_lens = tel_area(0.143, 0)
    n_lens = 40
    npix = (elem / 2.4) ** 2
    t_tot, t_max, lim = 0.0, -1.0, None
    for key in n["ratios"]:
        lo, hi = dslm_filter(key)

        def f(T, key=key, lo=lo, hi=hi):
            tot = band_electrons(sc_full, lo, hi, a_lens, 0.45, elem**2, T)
            bkg = band_electrons(sc_cont, lo, hi, a_lens, 0.45, elem**2, T)
            var1 = DET_CCD_DSLM.variance(tot, T * u.s, n_pixels=npix)
            return combine(({key: n_lens * (tot - bkg) / np.sqrt(n_lens * float(var1))}, set()))

        T, _ = solve_time(f)
        t_tot += T
        if T > t_max:
            t_max, lim = T, key
    return t_tot, len(n["ratios"]), LINE_LABEL[lim]


# ======================================================================
# Calcul
# ======================================================================
def n_pointings(area_deg2, field_deg2):
    return max(1, int(np.ceil(area_deg2 / field_deg2 - 1e-9)))


rows = []
for n in NICHES:
    sc_full, sc_cont, comps = scenes(n)
    cache = {}
    for elem_tag, elem in ELEMENTS:
        for inst in FTS:
            for f2, det in inst["dets"]:
                src = inst.get("same_as", inst["key"])
                ck = (src, f2, elem_tag)
                if ck not in cache:
                    base = next(i for i in FTS if i["key"] == src)
                    cache[ck] = fts_pointing(base, det, n, sc_full, sc_cont, elem, comps)
                t, nc, lim, flags, nb, pix_eff = cache[ck]
                npt = n_pointings(n["area"], (inst["field"] / 60) ** 2)
                hours = npt * (t + nc * inst["ovh"]) / 3600
                variants = [(inst["key"], hours, inst["nights"], npt)]
                if inst["key"] == "Compact B ×1":
                    variants.append(("Compact 4×B", hours / 4, inst["nights"], npt))
                for name, hh, nights, np_ in variants:
                    rows.append(dict(
                        niche=n["name"], instrument=name, element=elem_tag, F2=f2,
                        t_pose_par_pointe_s=t, n_pointes=np_, n_cubes=nc,
                        temps_total_h=hh, duree_ans=hh / (8 * nights),
                        raie_limitante=lim, binning=nb, pixel_eff_arcsec=pix_eff,
                        notes=", ".join(sorted(flags))))
                print(f"{n['key']:7s} {elem_tag:4s} {inst['key']:16s} F²={f2} "
                      f"t={t:10.0f} s  {hours:10.2f} h  [{lim}] {' '.join(flags)}",
                      flush=True)

        if elem_tag == "35″":
            t, lim = lvm_pointing(n, sc_full, sc_cont, comps)
            npt = n_pointings(n["area"], 0.16)
            hours = npt * (t + 120) / 3600
            rows.append(dict(niche=n["name"], instrument="LVM", element=elem_tag,
                             F2="1", t_pose_par_pointe_s=t, n_pointes=npt,
                             n_cubes=1, temps_total_h=hours, duree_ans="",
                             raie_limitante=lim, binning="", pixel_eff_arcsec=35.3,
                             notes="nuits/an non données"))
            print(f"{n['key']:7s} {elem_tag:4s} {'LVM':16s} F²=1 t={t:10.0f} s  {hours:10.2f} h  [{lim}]")

        t, nf, lim = dslm_pointing(n, sc_full, sc_cont, elem)
        npt = n_pointings(n["area"], 1.6)
        hours = npt * (t + nf * DSLM_OVH_S) / 3600
        rows.append(dict(niche=n["name"], instrument="DSLM", element=elem_tag,
                         F2="1", t_pose_par_pointe_s=t, n_pointes=npt,
                         n_cubes=nf, temps_total_h=hours, duree_ans="",
                         raie_limitante=lim, binning="", pixel_eff_arcsec=2.4,
                         notes="Dragonfly équivalent : un filtre par raie, séquentiel ; "
                               "frais 300 s/filtre/pointé ; nuits/an non données"))
        print(f"{n['key']:7s} {elem_tag:4s} {'DSLM':16s} F²=1 t={t:10.0f} s  {hours:10.2f} h  [{lim}]")

with open(HERE / f"niches_etc{SUFFIX}.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    for r in rows:
        w.writerow({k: (f"{v:.4g}" if isinstance(v, float) else v) for k, v in r.items()})
print("->", HERE / f"niches_etc{SUFFIX}.csv")

# ======================================================================
# Écarts avec le modèle simple
# ======================================================================
simple_path = HERE / "res_simple.json"
if simple_path.exists():
    simple = json.load(open(simple_path))
    # F² du modèle simple : 1 pour SITELLE CCD, LVM, DSLM ; 2 pour les EMCCD
    # (DSLM : le modèle simple observe Hα et [NII] simultanément, ici en séquence)
    smap = {"SITELLE (CCD)": ("SITELLE (CCD)", "1"),
            "SITELLE + EMCCD": ("SITELLE + EMCCD", "2"),
            "THÉSÉE 12′": ("THÉSÉE 12′", "2"),
            "Compact B ×1": ("Compact B ×1", "2"),
            "Compact 4×B": ("Compact 4×B", "2"),
            "LVM": ("LVM", "1"), "DSLM": ("DSLM", "1")}
    out = []
    for n in NICHES:
        for skey, (ikey, f2) in smap.items():
            for elem_tag, _ in ELEMENTS:
                sv = simple[n["simple"]].get(f"{skey}|{elem_tag}")
                er = [r for r in rows if r["niche"] == n["name"] and r["instrument"] == ikey
                      and r["element"] == elem_tag and r["F2"] == f2]
                if sv is None or not er or er[0]["temps_total_h"] == "":
                    continue
                ev = er[0]["temps_total_h"]
                # frais (identiques dans les deux modèles : mêmes pointés, cubes, frais)
                ovh_s = {"LVM": 120, "DSLM": 300}.get(
                    ikey, next((i["ovh"] for i in FTS if i["key"] == ikey), 300))
                ovh_h = er[0]["n_pointes"] * er[0]["n_cubes"] * ovh_s / 3600
                if ikey == "Compact 4×B":
                    ovh_h /= 4
                pose_ratio = ((ev - ovh_h) / (sv - ovh_h)) if ikey != "LVM" else np.nan
                out.append(dict(niche=n["name"], instrument=ikey, element=elem_tag,
                                F2=f2, simple_h=f"{sv:.4g}", etc_h=f"{ev:.4g}",
                                frais_h=f"{ovh_h:.3g}",
                                rapport_etc_sur_simple=f"{ev / sv:.3g}",
                                rapport_pose_seule=f"{pose_ratio:.3g}",
                                raie_limitante_etc=er[0]["raie_limitante"]))
    with open(HERE / f"ecarts_etc_simple{SUFFIX}.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    print("->", HERE / f"ecarts_etc_simple{SUFFIX}.csv")

# ======================================================================
# Figure : deux panneaux (3" et 35"), une ligne par niche, temps total (log)
# ======================================================================
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

TEXT, MUTED, GRID = "#191919", "#6b6b6b", "#e6e6e6"
STYLE = [  # (clé, légende avec résolution, couleur, marqueur) : ordre fixe
    ("SITELLE (CCD)", "SITELLE, CCD (1,28″ binné)", "#2a78d6", "s"),
    ("SITELLE + EMCCD", "SITELLE + EMCCD, 3,5 m (0,32″)", "#eb6834", "D"),
    ("THÉSÉE 12′", "THÉSÉE 12′ (0,7″)", "#1baf7a", "^"),
    ("THÉSÉE 6′", "THÉSÉE 6′ (0,7″)", "#eda100", "v"),
    ("Compact B ×1", "iFTS compact B ×1 (1,7″)", "#e87ba4", "o"),
    ("Compact 4×B", "iFTS compact 4×B (1,7″)", "#008300", "*"),
    ("LVM", "LVM (fibres 35,3″)", "#6250d6", "h"),
    ("DSLM", "Dragonfly équivalent, un filtre par raie (2,4″)", "#e34948", "P"),
]
offs = np.linspace(-0.32, 0.32, len(STYLE))
fig, axes = plt.subplots(1, 2, figsize=(13, 6.8), sharey=True)
vals = [float(r["temps_total_h"]) for r in rows if r["temps_total_h"] != ""]
xlim = (10 ** np.floor(np.log10(min(vals))), 10 ** np.ceil(np.log10(max(vals)) + 0.3))
for ax, (elem_tag, _) in zip(axes, ELEMENTS):
    for iy, n in enumerate(NICHES):
        y0 = len(NICHES) - 1 - iy
        if iy % 2 == 0:
            ax.axhspan(y0 - 0.5, y0 + 0.5, color="#f6f6f4", zorder=0, lw=0)
        for (key, _, col, mk), dy in zip(STYLE, offs):
            sel = [r for r in rows if r["niche"] == n["name"] and r["instrument"] == key
                   and r["element"] == elem_tag]
            for r in sel:
                if r["temps_total_h"] == "":
                    ax.text(xlim[1] / 1.15, y0 + dy, "Dragonfly : raies manquantes", ha="right",
                            va="center", fontsize=7, color=MUTED)
                    continue
                filled = r["F2"] == "1"
                ax.plot(float(r["temps_total_h"]), y0 + dy, mk, ms=8 if mk != "*" else 11,
                        mfc=col if filled else "white", mec=col if not filled else "white",
                        mew=1.6 if not filled else 0.8, zorder=3)
    ax.axvline(8, color=MUTED, lw=0.8, ls=":", zorder=1)
    ax.text(8 * 1.08, len(NICHES) - 0.45, "1 nuit", fontsize=8, color=MUTED, va="top")
    ax.set_xscale("log")
    ax.set_xlim(*xlim)
    ax.set_ylim(-0.5, len(NICHES) - 0.5)
    ax.grid(axis="x", color=GRID, lw=0.8, zorder=0)
    ax.set_title(f"Élément de {elem_tag.replace('″', ' ″').replace(' ″', '″')} "
                 f"({'3″ × 3″' if elem_tag == '3″' else '35,3″, taille des fibres LVM'})",
                 fontsize=11, color=TEXT, loc="left")
    ax.set_xlabel("Temps total pour couvrir la cible, SNR ≥ 5 sur chaque raie (h)",
                  fontsize=10, color=TEXT)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.tick_params(colors=TEXT, labelsize=9)
axes[0].set_yticks(range(len(NICHES)))
axes[0].set_yticklabels([n["name"] for n in NICHES][::-1], fontsize=10, color=TEXT)
handles = [Line2D([], [], ls="", marker=mk, ms=8 if mk != "*" else 11, mfc=col, mec="white",
                  label=lab) for _, lab, col, mk in STYLE]
handles += [Line2D([], [], ls="", marker="o", ms=8, mfc="#888", mec="white",
                   label="plein : F² = 1 (comptage de photons, ou CCD)"),
            Line2D([], [], ls="", marker="o", ms=8, mfc="white", mec="#888", mew=1.6,
                   label="vide : F² = 2 (EMCCD amplifié)")]
fig.legend(handles=handles, loc="lower center", ncol=5, fontsize=8.5, frameon=False,
           bbox_to_anchor=(0.5, -0.005))
fig.suptitle("Vitesse de relevé par niche, ETC (ciel ESO SkyCalc sombre) ; SNR de raie : "
             + ("somme sur ±1,5 FWHM" if METHOD == "fenetre" else "ajustement du profil"), fontsize=12,
             color=TEXT, x=0.01, ha="left")
fig.tight_layout(rect=(0, 0.1, 1, 0.97))
for ext in ("png", "pdf"):
    fig.savefig(HERE / f"niches_etc{SUFFIX}.{ext}", dpi=200 if ext == "png" else None)
print("->", HERE / f"niches_etc{SUFFIX}.{{png,pdf}}")
