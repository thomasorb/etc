import numpy as np
import astropy.units as u
import pytest
from etc.spectrograph import Spectrograph

from etc.filter import Filter


def test_filter_unity_conserves_flux(
    flat_spectrum,
):

    #
    # Spectre : 4000 -> 8000 Å
    # soit 400 -> 800 nm
    #
    filt = Filter(
        center=600 * u.nm,
        width=400 * u.nm,
        edge=0 * u.nm,
        peak_transmission=1.0,
    )

    filtered = filt.apply(
        flat_spectrum
    )

    e0 = flat_spectrum.integrate()

    e1 = filtered.integrate()

    rel = (
        e1 / e0 - 1
    ).decompose().value

    assert abs(rel) < 1e-12


def test_filter_reduces_flux_as_expected(
    flat_spectrum,
):

    filt = Filter(
        center=650 * u.nm,
        width=100 * u.nm,
        edge=10 * u.nm,
        peak_transmission=1.0,
    )

    filtered = filt.apply(
        flat_spectrum
    )

    measured = (
        filtered.integrate()
        /
        flat_spectrum.integrate()
    ).decompose().value

    expected = np.mean(
        filt.transmission(
            flat_spectrum.wavelength
        )
    )

    assert np.isclose(
        measured,
        expected,
        rtol=1e-3,
    )

def test_filter_transmission_fraction(
    flat_spectrum,
):

    filt = Filter(
        center=650*u.nm,
        width=40*u.nm,
        edge=10*u.nm,
    )

    filtered = filt.apply(
        flat_spectrum
    )

    e0 = flat_spectrum.integrate()

    e1 = filtered.integrate()

    T = filt.transmission(
        flat_spectrum.wavelength
    )

    expected = np.mean(T)

    measured = (
        e1 / e0
    ).decompose().value

    assert np.isclose(
        measured,
        expected,
        rtol=1e-3,
    )


@pytest.mark.parametrize(
    "R",
    [
        500,
        1000,
        5000,
        10000,
        50000,
    ],
)
def test_total_electrons_independent_of_resolution(
    scene,
    telescope,
    R,
):

    spectro = Spectrograph(
        throughput=1.0,
        R_halpha=R,
        bandwidth=(
            3500*u.AA,
            9000*u.AA,
        ),
        pixel_size=1*u.arcsec,
    )

    obs = spectro.observe(
        scene,
        telescope=telescope,
        exposure_time=1*u.s,
    )

    total = np.sum(
        obs.flux.value
    )

    print(
        f"R={R}",
        total,
    )

def test_electron_conservation_vs_R(
    scene,
    telescope,
):

    totals = []

    for R in [
        500,
        1000,
        5000,
        10000,
        50000,
    ]:

        spectro = Spectrograph(
            throughput=1.0,
            R_halpha=R,
            bandwidth=(
                3500*u.AA,
                9000*u.AA,
            ),
            pixel_size=1*u.arcsec,
        )

        obs = spectro.observe(
            scene,
            telescope=telescope,
            exposure_time=1*u.s,
        )

        totals.append(
            np.sum(
                obs.flux.value
            )
        )

    ref = totals[0]

    for value in totals[1:]:

        rel = abs(
            value/ref - 1
        )

        assert rel < 1e-4
