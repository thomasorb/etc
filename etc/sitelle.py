"""
Courbes de transmission réelles de SITELLE, importées d'ORB
(scripts/import_orb_curves.py -> etc/data/sitelle/*.csv).

Nouveau module : ne change aucun comportement existant de l'ETC.

Modèle d'ORB (orb/photometry.py, Martin et al. 2021, éq. 12-15) :
    t(λ)  = t_atm(λ, masse d'air) · R_miroir(λ)² · t_optique,filtre(λ)
            · t_filtre(λ) · QE(λ)              (les DEUX caméras : QE moyen)
    ME(λ) = 4RT(λ) · ME_jitter(λ)² · ME_front d'onde(λ)
    ME_jitter = 1 - 2 π² δ² σ²      (δ = jitter OPD, 16 nm)
    ME_fo     = 1 - 2 π² Δ² σ²      (erreur de front d'onde λ/30)
t s'applique à tout le flux (bruit), ME seulement au signal modulé.
"""

from functools import lru_cache
from pathlib import Path

import numpy as np
import astropy.units as u

DATA = Path(__file__).parent / "data" / "sitelle"
OPD_JITTER_NM = 16.0          # config.sitelle.orb
WF_ERROR = 1 / 30.0           # config.sitelle.orb
FILTERS = ("SN1", "SN2", "SN3", "C1", "C2", "C3", "C4")


@lru_cache(maxsize=None)
def load_curve(name):
    """(lambda_nm, valeur) d'une courbe de etc/data/sitelle/<name>.csv."""
    rows = [l for l in open(DATA / f"{name}.csv", encoding="utf-8")
            if l.strip() and l[0] not in "#l"]
    a = np.array([[float(x) for x in l.split(",")] for l in rows])
    return a[:, 0], a[:, 1]


def curve(name, wavelength):
    """Courbe interpolée sur `wavelength` (Quantity), 0 hors domaine."""
    lam = u.Quantity(wavelength).to_value(u.nm)
    x, y = load_curve(name)
    return np.interp(lam, x, y, left=0.0, right=0.0)


def _sigma_nm(wavelength):
    return 1.0 / u.Quantity(wavelength).to_value(u.nm)  # nm^-1


def modulation_efficiency(wavelength, opd_jitter_nm=OPD_JITTER_NM, wf_error=WF_ERROR):
    """ME(λ) de SITELLE (orb.photometry.get_modulation_efficiency)."""
    s = _sigma_nm(wavelength)
    me_j = 1.0 - 2 * np.pi**2 * opd_jitter_nm**2 * s**2
    v_m = (632.8 * wf_error / 4.0) ** 2
    delta_sq = 8 * (v_m + 2 * v_m * np.cos(np.deg2rad(33.5)) ** 2 + v_m)
    me_wf = 1.0 - 2 * np.pi**2 * delta_sq * s**2
    return curve("4RT", wavelength) * me_j**2 * me_wf


def atmosphere(wavelength, airmass=1.0):
    """Transmission atmosphérique (Mauna Kea, ORB)."""
    return 10 ** (-curve("atm_ext_MAUNA_KEA", wavelength) * airmass / 2.5)


def transmission(filter_name, wavelength, airmass=1.0, cameras=2,
                 include_atmosphere=True, include_telescope=True):
    """Transmission non modulée t(λ) (sans ME), deux caméras par défaut.

    cameras=1 : une seule caméra (moitié du flux, comme ORB camera_index != 0).
    """
    if filter_name not in FILTERS:
        raise ValueError(f"filtre inconnu {filter_name}")
    t = curve(f"optics_{filter_name}", wavelength) * curve(f"filter_{filter_name}", wavelength)
    t = t * 0.5 * (curve("QE_cam1", wavelength) + curve("QE_cam2", wavelength))
    if include_telescope:
        t = t * curve("mirror_CFHT", wavelength) ** 2
    if include_atmosphere:
        t = t * atmosphere(wavelength, airmass)
    if cameras == 1:
        t = t / 2
    return t


def apply_transmission(spectrum, t):
    """Spectre (Spectrum de l'ETC) multiplié par une transmission t(λ)
    (tableau sur sa grille). À utiliser avec throughput=1 dans
    Interferometer / Spectrograph."""
    return spectrum._clone(flux=spectrum.flux * t)


def mean_terms(filter_name, airmass=1.0, threshold=0.5):
    """Moyennes de chaque terme dans la bande passante du filtre
    (points où t_filtre > threshold x max), pour comparer à la table 2 de
    Martin et al. (2021). NB : le « t » de cette table vaut t x ME."""
    x, y = load_curve(f"filter_{filter_name}")
    lam = x[y > threshold * y.max()] * u.nm
    terms = {
        "t_atm": atmosphere(lam, airmass),
        "t_tel": curve("mirror_CFHT", lam) ** 2,
        "t_opt": curve(f"optics_{filter_name}", lam),
        "t_filter": curve(f"filter_{filter_name}", lam),
        "QE": 0.5 * (curve("QE_cam1", lam) + curve("QE_cam2", lam)),
        "ME": modulation_efficiency(lam),
        "t": transmission(filter_name, lam, airmass),
        "t_x_ME": transmission(filter_name, lam, airmass) * modulation_efficiency(lam),
    }
    return {k: float(np.mean(v)) for k, v in terms.items()}
