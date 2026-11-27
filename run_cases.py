"""
Rapport d'efficacité iFTS / IFU dispersif pour les cas de cases.py.

    python -m figure_candidature.run_cases      (depuis la racine du dépôt)

Pour chaque (cas, iFTS, filtre, scénario de débit) :
  rho = SNR(Hα intégré, iFTS) / SNR(Hα intégré, IFU dispersif)
à MÊME télescope, MÊME temps de pose par pointé, MÊME élément spatial et MÊME R.
L'avantage de champ n'est PAS dans rho : il est déjà l'axe x de la figure.

iFTS : EMCCD Nüvü HNu 1024 (comme run_targets.py), ordre maximal compatible
avec le filtre ; comptage de photons si lambda < 0,3 e-/pixel/lecture, sinon
mode EM linéaire (choix que ferait l'observateur).
IFU : CCD conventionnel, 3 e- de bruit de lecture, même courant d'obscurité.

Sortie : figure_candidature/rho_cases.csv
"""

import csv
import io
import contextlib
import warnings
from pathlib import Path

import numpy as np
import astropy.units as u

from etc.stellar import StellarSpectrum
from etc.sky import SkySpectrum
from etc.emission import EmissionLineSpectrum
from etc.telescope import Telescope
from etc.spectrograph import Spectrograph
from etc.interferometer import Interferometer
from etc.detector import Detector
from etc.snr import line_snr_diff
from etc.common import crop_to_bandwidth

from figure_candidature.cases import CASES, IFTS_LIST, FILTERS, THROUGHPUT, SB

OUT = Path(__file__).with_name("rho_cases.csv")

with contextlib.redirect_stdout(io.StringIO()):
    SKY = SkySpectrum.dark().to_energy_flux()

DET_PC = Detector.hnu1024("gamma", gain=5000, photon_counting=True)
DET_LIN = Detector.hnu1024("gamma", gain=5000, photon_counting=False)
DET_CCD = Detector(bias_noise=3 * u.electron, dark_current=DET_PC.dark_current)


def scene(c):
    """(scène complète, scène sans raies) pour un cas."""
    base = SKY
    if c.continuum_mag is not None:
        with contextlib.redirect_stdout(io.StringIO()):
            base = SKY + (StellarSpectrum.old_population()
                          .scale_to_surface_brightness(c.continuum_mag))
    ctor = (EmissionLineSpectrum.hii_region if c.kind == "hii"
            else EmissionLineSpectrum.supernova_remnant)
    rest = ctor(wavelength=base.wavelength / (1 + c.z),
                halpha_surface_brightness=c.halpha_sb * SB,
                sigma_velocity=c.sigma_kms * u.km / u.s)
    full = base._clone(flux=base.flux + rest.flux / (1 + c.z))
    return full, base


def snr(inst, tel, sc, cont, lam, T):
    obs = inst.observe(sc, tel, T)
    obs_c = inst.observe(cont, tel, T)
    r = line_snr_diff(obs, obs_c, lam, inst.fwhm_at(lam))
    return np.nan if r is None else r["snr"]


def fts_snr(kw, tel, sc, cont, lam, T):
    """Comptage de photons si valide, sinon EM linéaire."""
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        s_pc = snr(Interferometer(detector=DET_PC, **kw), tel, sc, cont, lam, T)
    pc_ok = not any("comptage" in str(x.message) for x in w)
    if pc_ok:
        return s_pc, "PC"
    s_lin = snr(Interferometer(detector=DET_LIN, **kw), tel, sc, cont, lam, T)
    return s_lin, "EM"


rows = []
for c in CASES:
    sc_full, sc_cont = scene(c)
    T = c.T_hours * 3600 * u.s
    lam = 6562.8 * (1 + c.z) * u.AA
    for ins in IFTS_LIST:
        tel = Telescope(collecting_area=ins.area_m2 * u.m**2,
                        throughput=ins.tel_throughput)
        element = max(c.element_arcsec, ins.seeing_arcsec)
        binning = max(1, int(round(element / ins.pixel_arcsec)))
        for fname, (lo, hi) in FILTERS:
            band = (lo * (1 + c.z) * u.AA, hi * (1 + c.z) * u.AA)
            win = (band[0] - 60 * u.AA, band[1] + 60 * u.AA)
            sc = crop_to_bandwidth(sc_full, win)
            cont = crop_to_bandwidth(sc_cont, win)
            for scen, thr in THROUGHPUT.items():
                common = dict(R_halpha=ins.R, bandwidth=band,
                              pixel_size=ins.pixel_arcsec * u.arcsec,
                              binning=binning)
                s_ifu = snr(Spectrograph(throughput=thr["ifu"], detector=DET_CCD,
                                         **common), tel, sc, cont, lam, T)
                s_fts, mode = fts_snr(dict(throughput=thr["fts"], order=None,
                                           zpd_fraction=0.0, **common),
                                      tel, sc, cont, lam, T)
                rows.append(dict(
                    case=c.key, question=c.question, ifts=ins.key, filter=fname,
                    scenario=scen, T_h=c.T_hours, element_arcsec=binning * ins.pixel_arcsec,
                    binning=binning, R=ins.R, sb=c.halpha_sb,
                    snr_ifu=s_ifu, snr_fts=s_fts, fts_mode=mode,
                    rho=s_fts / s_ifu))
                print(f"{c.key:6s} {ins.key:8s} {fname[:6]:6s} {scen:8s} "
                      f"bin={binning:2d} IFU={s_ifu:7.1f} FTS={s_fts:6.1f} [{mode}] "
                      f"rho={s_fts / s_ifu:.3f}", flush=True)

with open(OUT, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
print("->", OUT)
