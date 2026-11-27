import numpy as np
import astropy.units as u

from etc.spectrum import Spectrum

from astropy.constants import h,c


def test_to_photons():

    wave = np.array([5000]) * u.AA

    flux = (
        np.array([1e-16])
        * u.erg
        / u.cm**2
        / u.s
        / u.AA
    )

    spec = Spectrum(
        wavelength=wave,
        flux=flux,
    )

    photons = spec.to_photons()

    expected = (
        flux
        /
        (h * c / wave)
    )

    rel = (
        photons.flux
        /
        expected
        - 1
    ).decompose().value

    assert abs(rel[0]) < 1e-12