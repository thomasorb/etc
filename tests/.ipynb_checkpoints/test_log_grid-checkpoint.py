import numpy as np
import astropy.units as u
from etc.spectrum import Spectrum

def test_to_log_grid_preserves_flux(
    sinusoidal_spectrum,
):

    spec = sinusoidal_spectrum

    rebinned = spec.to_log_grid(
        4000
    )

    rel = (
        rebinned.integrate()
        /
        spec.integrate()
        - 1
    ).decompose().value

    assert abs(rel) < 1e-10


def test_to_log_grid_size(
    sinusoidal_spectrum,
):

    spec = sinusoidal_spectrum

    rebinned = spec.to_log_grid(
        1234
    )

    assert len(rebinned) == 1234


def test_to_log_grid_is_logarithmic(
    sinusoidal_spectrum,
):

    spec = sinusoidal_spectrum

    rebinned = spec.to_log_grid(
        5000
    )

    ratio = (
        rebinned.wavelength[1:]
        /
        rebinned.wavelength[:-1]
    ).value

    assert np.allclose(
        ratio,
        ratio[0],
        rtol=1e-10,
    )

def test_to_log_grid_not_linear(
    sinusoidal_spectrum,
):

    spec = sinusoidal_spectrum

    rebinned = spec.to_log_grid(
        5000
    )

    dl = np.diff(
        rebinned.wavelength.value
    )

    assert not np.allclose(
        dl,
        dl[0],
        rtol=1e-3,
    )