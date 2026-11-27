# tests/conftest.py
from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from etc.spectrum import Spectrum

import numpy as np
import astropy.units as u
import pytest

from etc.spectrum import Spectrum


@pytest.fixture
def flat_spectrum():

    wave = np.linspace(
        4000,
        8000,
        10000,
    ) * u.AA

    flux = (
        np.ones_like(wave.value)
        * 1e-16
        * u.erg
        / u.cm**2
        / u.s
        / u.AA
    )

    return Spectrum(
        wavelength=wave,
        flux=flux,
        native_fwhm=0.05*u.AA,
    )


@pytest.fixture
def sinusoidal_spectrum():

    wave = np.linspace(
        4000,
        8000,
        10000,
    ) * u.AA

    flux = (
        (
            1
            + 0.2*np.sin(
                wave.value/50
            )
        )
        * 1e-16
        * u.erg
        / u.cm**2
        / u.s
        / u.AA
    )

    return Spectrum(
        wavelength=wave,
        flux=flux,
        native_fwhm=0.05*u.AA,
    )


from etc.sky import SkySpectrum
from etc.stellar import StellarSpectrum
from etc.telescope import Telescope


@pytest.fixture
def scene():

    return (
        SkySpectrum.dark().to_energy_flux()
        +
        StellarSpectrum
            .old_population()
            .scale_to_surface_brightness(
                21
            )
    )


@pytest.fixture
def telescope():

    return Telescope(
        collecting_area=8.7*u.m**2,
        throughput=1.0,
    )


@pytest.fixture
def exposure_time():

    return 1*u.s