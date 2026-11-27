import numpy as np
import astropy.units as u

from etc.spectrum import Spectrum

def test_addition():

    wave = np.linspace(
        4000,
        5000,
        1000
    ) * u.AA

    f = (
        np.ones(1000)
        * 1e-16
        * u.erg
        / u.cm**2
        / u.s
        / u.AA
    )

    s1 = Spectrum(
        wave,
        f,
    )

    s2 = Spectrum(
        wave,
        f,
    )

    s3 = s1 + s2

    assert np.allclose(
        s3.flux.value,
        2*f.value
    )