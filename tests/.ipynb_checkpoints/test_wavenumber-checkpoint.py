import numpy as np
import astropy.units as u

def test_wavenumber_energy_conservation(
    sinusoidal_spectrum
):

    spec = sinusoidal_spectrum

    spec_sigma = (
        spec.to_wavenumber()
    )

    e1 = spec.integrate()

    e2 = spec_sigma.integrate()

    rel = (
        e2/e1 - 1
    ).decompose().value

    assert abs(rel) < 1e-8


def test_wavenumber_roundtrip(
    sinusoidal_spectrum
):

    spec = sinusoidal_spectrum

    recovered = (
        spec
        .to_wavenumber()
        .to_wavelength()
    )

    recovered = (
        recovered
        .rebin_flux_conserving(
            spec.wavelength
        )
    )

    rel = (
        recovered.integrate()
        /
        spec.integrate()
        - 1
    ).decompose().value

    assert abs(rel) < 1e-8


def test_wavenumber_roundtrip_flux_shape(
    sinusoidal_spectrum
):

    spec = sinusoidal_spectrum

    recovered = (
        spec
        .to_wavenumber()
        .to_wavelength()
        .rebin_flux_conserving(
            spec.wavelength
        )
    )

    rel = np.max(
        np.abs(
            (
                recovered.flux
                -
                spec.flux
            )
            /
            spec.flux
        ).value
    )

    assert rel < 1e-4
