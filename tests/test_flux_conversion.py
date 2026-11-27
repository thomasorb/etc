import numpy as np

import astropy.units as u

from etc.spectrum import Spectrum


# ==========================================================
# Helpers
# ==========================================================

def make_energy_spectrum():

    wave = np.linspace(
        4000,
        8000,
        10000,
    ) * u.AA

    flux = (
        (
            1
            + 0.2 * np.sin(
                wave.value / 50
            )
        )
        * 1e-16
        * u.erg
        / u.s
        / u.cm**2
        / u.AA
    )

    return Spectrum(
        wavelength=wave,
        flux=flux,
    )


def make_photon_spectrum():

    wave = np.linspace(
        4000,
        8000,
        10000,
    ) * u.AA

    flux = (
        (
            1
            + 0.2 * np.sin(
                wave.value / 50
            )
        )
        * u.photon
        / u.s
        / u.cm**2
        / u.AA
    )

    return Spectrum(
        wavelength=wave,
        flux=flux,
    )




# ==========================================================
# Flux type detection
# ==========================================================

def test_is_photon_flux():

    spec = make_photon_spectrum()

    assert spec.is_photon_flux


def test_is_not_photon_flux():

    spec = make_energy_spectrum()

    assert not spec.is_photon_flux


# ==========================================================
# Energy <-> photon conversions
# ==========================================================

def test_energy_roundtrip():

    spec = make_energy_spectrum()

    recovered = (
        spec
        .to_nlambda()
        .to_flambda()
    )

    rel = (
        recovered.integrate()
        /
        spec.integrate()
        - 1
    ).decompose().value

    assert abs(rel) < 1e-8


def test_photon_roundtrip():

    spec = make_photon_spectrum()

    recovered = (
        spec
        .to_flambda()
        .to_nlambda()
    )

    rel = (
        recovered.integrate()
        /
        spec.integrate()
        - 1
    ).decompose().value

    assert abs(rel) < 1e-8


# ==========================================================
# Wavelength unit conversions
# ==========================================================

def test_to_flambda_nm():

    spec = make_energy_spectrum()

    converted = spec.to_flambda(
        u.nm
    )

    rel = (
        converted.integrate()
        /
        spec.integrate()
        - 1
    ).decompose().value

    assert abs(rel) < 1e-8


def test_to_flambda_um():

    spec = make_energy_spectrum()

    converted = spec.to_flambda(
        u.um
    )

    rel = (
        converted.integrate()
        /
        spec.integrate()
        - 1
    ).decompose().value

    assert abs(rel) < 1e-8


# ==========================================================
# SkyCalc-like spectrum
# ==========================================================

def test_skycalc_like_conversion():

    wave = np.linspace(
        300,
        1000,
        50000,
    ) * u.nm

    flux = (
        np.ones(
            len(wave)
        )
        * 1e12
        * u.photon
        /
        u.s
        /
        u.m**2
        /
        u.um
        /
        u.arcsec**2
    )

    spec = Spectrum(
        wavelength=wave,
        flux=flux,
    )

    recovered = (
        spec
        .to_flambda()
        .to_nlambda()
    )

    rel = (
        recovered.integrate()
        /
        spec.integrate()
        - 1
    ).decompose().value

    assert abs(rel) < 1e-8


# ==========================================================
# Shape preservation
# ==========================================================

def test_roundtrip_flux_shape_energy():

    spec = make_energy_spectrum()

    recovered = (
        spec
        .to_nlambda()
        .to_flambda()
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

    assert rel < 1e-8


def test_roundtrip_flux_shape_photons():

    spec = make_photon_spectrum()

    recovered = (
        spec
        .to_flambda()
        .to_nlambda()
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

    assert rel < 1e-8


# ==========================================================
# Flux conservation after unit changes
# ==========================================================

def test_photon_um_to_energy_aa():

    wave = np.linspace(
        300,
        1000,
        10000,
    ) * u.nm

    flux = (
        np.ones(
            len(wave)
        )
        * 1e12
        * u.photon
        /
        u.s
        /
        u.m**2
        /
        u.um
        /
        u.arcsec**2
    )

    spec = Spectrum(
        wavelength=wave,
        flux=flux,
    )

    flambda = spec.to_flambda(
        u.AA
    )

    recovered = (
        flambda
        .to_nlambda(
            u.um
        )
    )

    rel = (
        recovered.integrate()
        /
        spec.integrate()
        - 1
    ).decompose().value

    assert abs(rel) < 1e-8
