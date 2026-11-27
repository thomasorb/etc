import numpy as np
import astropy.units as u
from etc.spectrum import Spectrum

def total_flux(spec):
    """
    Flux intégré du spectre sous l'hypothèse
    d'un flux constant dans chaque pixel.
    """
    return np.sum(
        spec.flux
        * np.diff(spec.pixel_edges())
    )

def test_rebin_preserves_flux(
    sinusoidal_spectrum
):

    spec = sinusoidal_spectrum

    rebinned = spec.rebin_flux_conserving(
        np.linspace(
            4000,
            8000,
            3000
        ) * u.AA
    )

    e1 = total_flux(spec)
    e2 = total_flux(rebinned)

    rel = (
        e2 / e1 - 1
    ).decompose().value

    assert abs(rel) < 1e-12

def test_rebin_roundtrip(
    sinusoidal_spectrum
):

    spec = sinusoidal_spectrum

    coarse = spec.rebin_flux_conserving(
        np.linspace(
            4000,
            8000,
            2000
        ) * u.AA
    )

    fine = coarse.rebin_flux_conserving(
        spec.wavelength
    )

    rel = (
        total_flux(fine)
        /
        total_flux(spec)
        - 1
    ).decompose().value

    print(spec.pixel_edges()[0])
    print(spec.pixel_edges()[-1])
    
    print(coarse.pixel_edges()[0])
    print(coarse.pixel_edges()[-1])
    
    print(fine.pixel_edges()[0])
    print(fine.pixel_edges()[-1])

    assert abs(rel) < 1e-12


import pytest


@pytest.mark.parametrize(
    "npts",
    [
        500,
        1000,
        2000,
        3000,
        5000,
        15000,
    ]
)
def test_rebin_flux_conservation_many_grids(
    sinusoidal_spectrum,
    npts,
):

    spec = sinusoidal_spectrum

    rebinned = spec.rebin_flux_conserving(
        np.linspace(
            4000,
            8000,
            npts
        ) * u.AA
    )

    rel = (
        total_flux(rebinned)
        /
        total_flux(spec)
        - 1
    ).decompose().value

    assert abs(rel) < 1e-12


def test_rebin_constant_spectrum():

    wave = np.linspace(
        4000,
        8000,
        10000
    ) * u.AA

    flux = (
        np.ones_like(
            wave.value
        )
        * 1e-16
        * u.erg
        / u.s
        / u.cm**2
        / u.AA
    )

    spec = Spectrum(
        wavelength=wave,
        flux=flux,
    )

    rebinned = spec.rebin_flux_conserving(
        np.linspace(
            4000,
            8000,
            721
        ) * u.AA
    )

    print(
        total_flux(spec)
    )
    
    print(
        total_flux(rebinned)
    )
    
    print(
        (
            total_flux(rebinned)
            /
            total_flux(spec)
            - 1
        ).decompose()
    )

    assert np.isclose(
        total_flux(spec).value,
        total_flux(rebinned).value,
        rtol=1e-12,
    )


def test_rebin_roundtrip_flux_conservation(
    sinusoidal_spectrum
):
    spec = sinusoidal_spectrum

    coarse = spec.rebin_flux_conserving(
        np.linspace(4000, 8000, 2000) * u.AA
    )

    fine = coarse.rebin_flux_conserving(
        spec.wavelength
    )

    rel1 = (
        total_flux(coarse)
        /
        total_flux(spec)
        - 1
    ).decompose().value

    rel2 = (
        total_flux(fine)
        /
        total_flux(coarse)
        - 1
    ).decompose().value

    assert abs(rel1) < 1e-12
    assert abs(rel2) < 1e-12


def test_many_roundtrips(
    sinusoidal_spectrum,
):

    spec = sinusoidal_spectrum

    cur = spec

    for n in (
        1000,
        5000,
        2000,
        15000,
        3000,
        10000,
    ):
        cur = cur.rebin_flux_conserving(
            np.linspace(
                4000,
                8000,
                n
            ) * u.AA
        )

    rel = (
        total_flux(cur)
        /
        total_flux(spec)
        - 1
    ).decompose().value

    assert abs(rel) < 1e-12

def test_rebin_to_log_grid_preserves_flux(
    sinusoidal_spectrum
):

    spec = sinusoidal_spectrum

    wave = np.geomspace(
        4000,
        8000,
        4000,
    ) * u.AA

    rebinned = (
        spec.rebin_to_grid(
            wave
        )
    )

    rel = (
        rebinned.integrate()
        /
        spec.integrate()
        - 1
    ).decompose().value

    assert abs(rel) < 1e-10