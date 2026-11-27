import numpy as np
import astropy.units as u

def test_convolution_preserves_flux(
    sinusoidal_spectrum
):

    spec = sinusoidal_spectrum

    conv = (
        spec.convolve_constant_fwhm(
            0.5*u.AA
        )
    )

    e1 = spec.integrate()
    e2 = conv.integrate()

    rel = (
        e2/e1 - 1
    ).decompose().value

    assert abs(rel) < 1e-8


def test_convolution_smooths_signal(
    sinusoidal_spectrum
):

    spec = sinusoidal_spectrum

    conv = (
        spec.convolve_constant_fwhm(
            2*u.AA
        )
    )

    assert (
        np.std(
            conv.flux.value
        )
        <
        np.std(
            spec.flux.value
        )
    )

def test_small_convolution_returns_copy(
    flat_spectrum
):

    conv = (
        flat_spectrum
        .convolve_constant_fwhm(
            1e-6 * u.AA
        )
    )

    assert np.allclose(
        conv.flux.value,
        flat_spectrum.flux.value
    )

def test_convolution_preserves_flux2(
    sinusoidal_spectrum
):

    conv = (
        sinusoidal_spectrum
        .convolve_constant_fwhm(
            1*u.AA
        )
    )

    rel = (
        conv.integrate()
        /
        sinusoidal_spectrum.integrate()
        - 1
    ).decompose().value

    assert abs(rel) < 1e-6