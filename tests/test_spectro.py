"""Conservation des électrons du spectrographe quand R varie."""

import numpy as np
import astropy.units as u
import pytest

from etc.spectrum import Spectrum
from etc.spectrograph import Spectrograph
from etc.telescope import Telescope
from etc.sky import preset

TEL = Telescope(collecting_area=1 * u.m**2)
BAND = (4000 * u.AA, 8000 * u.AA)
RS = (500, 1000, 5000, 10000, 50000)


def total(scene, R):
    sp = Spectrograph(throughput=1.0, R_halpha=R, bandwidth=BAND, pixel_size=1 * u.arcsec)
    return sp.observe(scene, TEL, 1 * u.s).flux.value.sum()


def test_flat_continuum_conserved_vs_R():
    wl = np.arange(3800, 8200, 0.05) * u.AA
    sc = Spectrum(wavelength=wl, flux=np.full(wl.shape, 1e-17) * u.erg / u.s / u.cm**2 / u.AA / u.arcsec**2,
                  native_fwhm=None)
    ref = total(sc, RS[0])
    for R in RS[1:]:
        assert total(sc, R) / ref == pytest.approx(1.0, abs=1e-10)


def test_sky_conserved_vs_R():
    """Ciel à raies : écart < 0,5 %, dû aux raies proches des bords de bande
    dont l'aile sort de la bande à basse résolution (3.7e-3 mesuré à R=500)."""
    sky = preset("paranal", crop=(3800 * u.AA, 8200 * u.AA))
    ref = total(sky, RS[-1])
    for R in RS[:-1]:
        assert total(sky, R) / ref == pytest.approx(1.0, abs=5e-3)
