#!/usr/bin/env python

from pathlib import Path

import numpy as np
import fsps

from astropy.io import fits


# ==========================================================
# Output directory
# ==========================================================

ROOT = (
    Path(__file__)
    .resolve()
    .parents[1]
)

OUTPUT_DIR = (
    ROOT
    / "etc"
    / "data"
    / "stars"
)

OUTPUT_DIR.mkdir(
    parents=True,
    exist_ok=True,
)


# ==========================================================
# FSPS model
# ==========================================================

sp = fsps.StellarPopulation(
    sfh=0,          # SSP
    zcontinuous=1,
    logzsol=0.0,
)


# ==========================================================
# Utility
# ==========================================================

def build_population(
    age_gyr,
    filename,
    population_name,
):
    """
    Generate one SSP spectrum.
    """

    wave, flux = (
        sp.get_spectrum(
            tage=age_gyr
        )
    )

    # ------------------------------------------------------
    # Restrict to optical range
    # ------------------------------------------------------

    mask = (
        (wave >= 3000)
        &
        (wave <= 20000)
    )

    wave = wave[mask]
    flux = flux[mask]

    # ------------------------------------------------------
    # Normalize at 5500 A
    # ------------------------------------------------------

    norm = np.interp(
        5500.0,
        wave,
        flux,
    )

    flux = flux / norm

    # ------------------------------------------------------
    # FITS columns
    # ------------------------------------------------------

    c1 = fits.Column(
        name="lam",
        format="D",
        unit="Angstrom",
        array=wave,
    )

    c2 = fits.Column(
        name="flux",
        format="D",
        unit="relative",
        array=flux,
    )

    table = (
        fits.BinTableHDU
        .from_columns(
            [c1, c2]
        )
    )

    # ------------------------------------------------------
    # Header
    # ------------------------------------------------------

    hdr = fits.Header()

    hdr["SOURCE"] = (
        "FSPS"
    )

    hdr["POPTYPE"] = (
        population_name
    )

    hdr["AGE_GYR"] = (
        age_gyr
    )

    hdr["LOGZSOL"] = (
        0.0
    )

    hdr["NORM"] = (
        "F5500=1"
    )

    primary = fits.PrimaryHDU(
        header=hdr
    )

    hdul = fits.HDUList(
        [
            primary,
            table,
        ]
    )

    output_file = (
        OUTPUT_DIR
        / filename
    )

    hdul.writeto(
        output_file,
        overwrite=True,
    )

    print(
        f"Saved: {output_file}"
    )


# ==========================================================
# Old population
# ==========================================================

build_population(
    age_gyr=12.0,
    filename="old_population.fits",
    population_name="old",
)


# ==========================================================
# Young population
# ==========================================================

build_population(
    age_gyr=0.1,
    filename="young_population.fits",
    population_name="young",
)


print("")
print("Done.")