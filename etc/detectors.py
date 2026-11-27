"""
Bibliothèque de détecteurs (B8). Nouveau module ; Detector est inchangé.

Valeurs par défaut et sources :
  ccd()      CCD conventionnel, F² = 1. SITELLE : 4,5 e⁻ (param_Sitelle.txt de
             l'ETC du CFHT) ; énoncé : 3,5 e⁻. Lecture 1 fois par pose/pas.
  emccd()    Nüvü HNu 1024 (Detector.hnu1024) : mode amplifié F² = 2
             ('em') ou comptage de photons ('pc', efficacité 0,91).
  qcmos()    CMOS de type qCMOS (Hamamatsu ORCA-Quest, fiche technique, à
             vérifier) : 0,27 e⁻ rms en mode « ultra quiet » (~5 im/s plein
             cadre), obscurité ~0,006 e⁻/pixel/s refroidi à -35 °C, pas de
             CIC, F² = 1.
"""

import astropy.units as u

from .detector import Detector


def ccd(read_noise=3.5, dark=0.002, frame_time=None):
    return Detector(bias_noise=read_noise * u.electron,
                    dark_current=dark * u.electron / u.s,
                    frame_time=None if frame_time is None else frame_time * u.s)


def emccd(mode="pc", model="gamma", gain=5000, fps=None):
    if mode not in ("pc", "em"):
        raise ValueError("mode : 'pc' (comptage de photons) ou 'em' (amplifié)")
    return Detector.hnu1024(model, gain=gain, photon_counting=(mode == "pc"), fps=fps)


def qcmos(read_noise=0.27, dark=0.006, fps=5.0):
    return Detector(bias_noise=read_noise * u.electron,
                    dark_current=dark * u.electron / u.s,
                    frame_time=(1.0 / fps) * u.s)


LIBRARY = {
    "ccd": ccd,
    "emccd_em": lambda **kw: emccd("em", **kw),
    "emccd_pc": lambda **kw: emccd("pc", **kw),
    "qcmos": qcmos,
}


def make(name, **kw):
    return LIBRARY[name](**kw)
