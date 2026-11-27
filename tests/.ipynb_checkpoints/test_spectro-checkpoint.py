import pytest
import astropy.units as u

from etc.spectrograph import Spectrograph
import numpy as np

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
def test_total_electrons_independent_of_R(
    scene,
    telescope,
    exposure_time,
    R,
):

    spec = Spectrograph(
        throughput=1.0,
        R_halpha=R,
        bandwidth=(
            4000*u.AA,
            8000*u.AA,
        ),
        pixel_size=1*u.arcsec,
    )

    obs = spec.observe(
        scene,
        telescope=telescope,
        exposure_time=exposure_time,
    )

    total_electrons = (
        np.sum(
            obs.flux
        )
    )

    print(
        R,
        total_electrons
    )


def test_flux_conservation_vs_resolution(

    scene,
    telescope,
):

    results = []

    for R in [
        1000,
        5000,
        10000,
        50000,
    ]:

        spec = Spectrograph(
            throughput=1.0,
            R_halpha=R,
            bandwidth=(
                4000*u.AA,
                8000*u.AA,
            ),
            pixel_size=1*u.arcsec,
        )

        obs = spec.observe(
            scene,
            telescope=telescope,
            exposure_time=1*u.s,
        )

        results.append(
            np.sum(
                obs.flux.value
            )
        )

    ref = results[0]

    for value in results[1:]:

        rel = abs(
            value/ref - 1
        )

        assert rel < 1e-6