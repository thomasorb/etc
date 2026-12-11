"""Cadence de la caméra en balayage continu (correctif du 2026-12-10) :
- frame_policy='optimal' ne dépasse plus fps_max (ceil -> plafond entier) ;
- un avertissement signale une cadence > fps_max ou un comptage de photons
  au-dessus de pc_lambda_max."""
import warnings

import numpy as np
import astropy.units as u
import pytest

from etc.fts import ScanningInterferometer
from etc.telescope import Telescope
from etc.spectrum import Spectrum
from etc.detector import Detector

TEL = Telescope(collecting_area=1.5884 * u.m**2)


def flat_scene(level=1e-17):
    lam = np.linspace(4700, 7000, 20000) * u.AA
    return Spectrum(wavelength=lam, flux=np.full(lam.shape, level)
                    * u.erg / u.s / u.cm**2 / u.AA / u.arcsec**2, native_fwhm=None)


def ins(mode, k=8):
    return ScanningInterferometer(
        throughput=0.35, modulation_efficiency=0.9, pixel_size=0.7 * u.arcsec,
        detector=Detector.emccd(mode), zpd_fraction=0.2, cameras=2,
        bandwidth=(4783 * u.AA, 6862 * u.AA), R_halpha=3500, order=0,
        scan_mode="continuous", scan_oversampling=k, frame_policy="optimal")


def frames(i, T, level):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        obs = i.observe(flat_scene(level), TEL, T * u.s)
    return obs.meta["frames"], [str(x.message) for x in w]


@pytest.mark.parametrize("k", [2, 8])
def test_optimal_never_exceeds_fps_max(k):
    i = ins("pc", k)
    fr, _ = frames(i, 5 * 3600, 1e-16)
    assert fr["cadence_hz"] <= i.fps_max * (1 + 1e-6)


def test_warning_pc_saturated():
    i = ins("pc", 8)
    fr, msgs = frames(i, 5 * 3600, 1e-15)
    assert not fr["pc_ok"]
    assert any("pc_lambda_max" in m for m in msgs)


def test_warning_scan_too_fast():
    i = ins("em", 8)          # ~58 000 échantillons en 60 s -> > 16,7 im/s
    _, msgs = frames(i, 60, 1e-17)
    assert any("fps_max" in m and "trop rapide" in m for m in msgs)


def test_no_warning_when_feasible():
    i = ins("em", 8)          # 5 h : 0,31 s par échantillon, 1 image -> 3,2 im/s
    fr, msgs = frames(i, 5 * 3600, 1e-17)
    assert fr["cadence_hz"] < i.fps_max
    assert not any("fps_max" in m for m in msgs)
