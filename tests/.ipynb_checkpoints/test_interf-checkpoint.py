import numpy as np
import astropy.units as u
import pytest
from etc.spectrograph import Spectrograph

from etc.interferometer import Interferometer
from etc.filter import H_ALPHA


def test_detected_spectrum_conserves_electrons(
    scene,
    telescope,
):

    fts = Interferometer(
        throughput=1.0,
        R_halpha=5000,
        filter=H_ALPHA,
        pixel_size=1*u.arcsec,
    )

    spec = fts.detected_spectrum(
        scene,
        telescope,
        1*u.s,
    )

    interf = fts.make_interferogram(
        scene,
        telescope,
        1*u.s,
    )

    reconstructed = fts.reconstruct(
        interf
    )

    rel = (
        np.sum(
            reconstructed.flux.value
        )
        /
        np.sum(
            spec.flux.value
        )
        -
        1
    )

    assert abs(rel) < 1e-3
    
def test_fts_roundtrip_flux_conservation(
    scene,
    telescope,
):

    fts = Interferometer(
        throughput=1.0,
        R_halpha=5000,
        filter=H_ALPHA,
        pixel_size=1*u.arcsec,
    )

    spec = fts.detected_spectrum(
        scene,
        telescope,
        1*u.s,
    )

    interf = fts.make_interferogram(
        scene,
        telescope,
        1*u.s,
    )

    reconstructed = (
        fts.reconstruct(
            interf
        )
    )

    rel = (
        np.sum(
            reconstructed.flux.value
        )
        /
        np.sum(
            spec.flux.value
        )
        - 1
    )

    assert abs(rel) < 1e-3