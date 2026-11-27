"""Figures et tableaux de vérification (A3, A4) pour niches/VERIF_ETC.md.

    python niches/verif_plots.py
"""
import sys
from pathlib import Path

import numpy as np
import astropy.units as u

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from etc.emission import EmissionLineSpectrum  # noqa: E402
from etc.telescope import Telescope  # noqa: E402
from etc.detector import Detector  # noqa: E402
from etc.snr import line_snr_fit, joint_line_fit  # noqa: E402
from etc.common import crop_to_bandwidth  # noqa: E402
from etc.fts_modes import ScanningInterferometer, resolution_table  # noqa: E402
from etc import skies  # noqa: E402

SB = u.erg / u.s / u.cm**2 / u.arcsec**2
sky = skies.sky("paranal", crop=(6450 * u.AA, 6700 * u.AA))
band = (6500 * u.AA, 6650 * u.AA)
tel = Telescope(collecting_area=1 * u.m**2)
T = 3600 * u.s
C = 299792.458


def line(lam, F, s_kms, v=0.0):
    return sky._clone(flux=EmissionLineSpectrum.from_lines(
        sky.wavelength, [(lam * (1 + v / C) * u.AA, F * SB)], sigma_velocity=s_kms * u.km / u.s).flux)


# ---------------- A3 : SNR (ajustement) en fonction de R
Rs = np.array([1000, 1500, 2000, 3000, 3500, 5000, 7000, 10000])
res = {}
for s_kms in (20, 50):
    fis, joi, sv = [], [], []
    for R in Rs:
        ins = ScanningInterferometer(throughput=0.35, R_halpha=float(R), bandwidth=band,
                                     pixel_size=3 * u.arcsec, detector=Detector(), order=None,
                                     zpd_fraction=0.2, oversample=4)
        scn = crop_to_bandwidth(sky._clone(flux=sky.flux + line(6562.8, 3e-17, s_kms).flux), band)
        obs = ins.observe(scn, tel, T)
        tp1 = lambda l0, v, s: ins.observe(crop_to_bandwidth(line(l0, 3e-17, s, v), band), tel, T).flux.value
        p = tp1(6562.8, 0, s_kms)
        fw = ins.fwhm_at(6562.8 * u.AA).to_value(u.AA)
        fis.append(line_snr_fit(obs, [obs._clone(flux=p * u.electron)], [fw]))
        j = joint_line_fit(obs, tp1, {"Ha": (6562.8, p.sum())}, s0=s_kms, dv=2, ds=2,
                           fwhm=lambda l: fw)
        joi.append(j["snr"]["Ha"])
        sv.append(j["sigma_v"])
    res[s_kms] = (np.array(fis), np.array(joi), np.array(sv))
    print(f"σ = {s_kms} km/s")
    for R, a, b, c in zip(Rs, fis, joi, sv):
        print(f"  R={R:6d}  SNR Fisher={a:6.2f}  SNR conjoint={b:6.2f}  σ_v={c:6.2f} km/s")

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
for (s_kms, (f, j, sv)), col in zip(res.items(), ("#2a78d6", "#eb6834")):
    ax[0].plot(Rs, f, "-o", color=col, label=f"Fisher, σ = {s_kms} km/s", ms=5, lw=2)
    ax[0].plot(Rs, j, "--s", color=col, label=f"conjoint, σ = {s_kms} km/s", ms=5, lw=2)
    ax[1].plot(Rs, sv, "-o", color=col, label=f"σ = {s_kms} km/s", ms=5, lw=2)
ax[0].set_xscale("log"); ax[0].set_xlabel("R (Hα)"); ax[0].set_ylabel("SNR Hα (1 h, 3″, 1 m², η = 0,35)")
ax[1].set_xscale("log"); ax[1].set_xlabel("R (Hα)"); ax[1].set_ylabel("précision sur la vitesse (km/s)")
for a in ax:
    a.grid(color="#e6e6e6"); a.legend(frameon=False, fontsize=8)
    for s in ("top", "right"):
        a.spines[s].set_visible(False)
fig.suptitle("A3 : raie Hα résolue (3e-17 erg/s/cm²/arcsec²), ciel sombre, détecteur idéal, ZPD 20 %", x=0.01, ha="left", fontsize=10)
fig.tight_layout()
(HERE / "v2").mkdir(exist_ok=True)
fig.savefig(HERE / "v2" / "a3_snr_vs_R.png", dpi=170)

# ---------------- A4 : R par raie, cube multibande à R(Hα) = 3500
lines = {"[OII]3727": 3727.4, "Hβ": 4861.33, "[OIII]5007": 5006.84, "Hα": 6562.8,
         "[NII]6583": 6583.45, "[SII]6716": 6716.44, "[SII]6731": 6730.82}
ins = ScanningInterferometer(throughput=0.35, R_halpha=3500.0, bandwidth=(3700 * u.AA, 6760 * u.AA),
                             pixel_size=1 * u.arcsec, order=0, zpd_fraction=0.2)
print("\nA4 : R par raie (R(Hα) = 3500, ordre 0, ZPD 20 %)")
for k, v in resolution_table(ins, {k: v * u.AA for k, v in lines.items()}).items():
    print(f"  {k:11s} R = {v:6.0f}")
