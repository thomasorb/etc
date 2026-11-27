# stellar.py

from __future__ import annotations

from pathlib import Path

import astropy.units as u
from astropy.io import fits

from .spectrum import Spectrum

import astropy.units as u

import numpy as np


class StellarSpectrum(Spectrum):

    DATA_DIR = (
        Path(__file__).parent
        / "data"
        / "stars"
    )

    # ==================================================
    # FITS loader
    # ==================================================

    @classmethod
    def from_fits(
        cls,
        filename,
    ):

        filename = Path(filename)

        with fits.open(filename) as hdul:

            header = hdul[0].header.copy()

            table = hdul[1].data
            columns = hdul[1].columns

        wavelength = (
            table["lam"]
            *
            u.Unit(
                columns["lam"].unit
            )
        )

        flux = (
            table["flux"]
            *
            u.dimensionless_unscaled
        )

        meta = {
            "source": "FSPS",
            "filename": str(filename),
            "header": dict(header),
        }

        return cls(
            wavelength=wavelength,
            flux=flux,
            native_fwhm=None,
            meta=meta,
        )

    # ==================================================
    # Library access
    # ==================================================

    @classmethod
    def load(
        cls,
        name,
    ):
        return cls.from_fits(
            cls.DATA_DIR
            / f"{name}.fits"
        )

    @classmethod
    def old_population(cls):
        return cls.load(
            "old_population"
        )

    @classmethod
    def young_population(cls):
        return cls.load(
            "young_population"
        )

    @classmethod
    def intermediate_population(cls):
        return cls.load(
            "intermediate_population"
        )

    # ==================================================
    # Metadata helpers
    # ==================================================

    @property
    def age(self):
        return self.meta["header"].get(
            "AGE"
        )

    @property
    def metallicity(self):
        return self.meta["header"].get(
            "METAL"
        )

    @property
    def fsps_header(self):
        return self.meta["header"]

    # ==================================================
    # Representation
    # ==================================================

    def __repr__(self):

        return (
            f"StellarPopSpectrum("
            f"{self.size:,} points, "
            f"{self.wmin:.1f} - "
            f"{self.wmax:.1f})"
        )

    # --------------------------------------------------
    # Utilities
    # --------------------------------------------------

    def flux_at(
        self,
        wavelength,
    ):
        """
        Interpolated flux density.
        """

        wavelength = (
            u.Quantity(wavelength)
            .to(self.wavelength.unit)
        )

        return (
            np.interp(
                wavelength.value,
                self.wavelength.value,
                self.flux.value,
            )
            *
            self.flux.unit
        )

    # --------------------------------------------------
    # Arbitrary normalization
    # --------------------------------------------------

    def normalize_at(
        self,
        wavelength,
        flux_density,
    ):
        """
        Renormalize spectrum so that

            F_lambda(wavelength)
                =
            flux_density
        """

        wavelength = u.Quantity(
            wavelength
        )

        flux_density = u.Quantity(
            flux_density
        )

        current = self.flux_at(
            wavelength
        )

        scale = (
            flux_density
            /
            current
        )

        return self * scale

    # --------------------------------------------------
    # AB magnitude normalization
    # --------------------------------------------------

    def scale_to_abmag(
        self,
        mag,
        wavelength=5500*u.AA,
    ):
        """
        Normalize the spectrum so that

            m_AB(wavelength) = mag

        approximated at a single wavelength.
        """

        wavelength = (
            u.Quantity(wavelength)
            .to(u.AA)
        )

        c_aa = (
            2.99792458e18
            * u.AA
            / u.s
        )

        fnu = (
            3631
            * u.Jy
        ) * 10**(
            -0.4 * mag
        )

        flambda = (
            fnu
            * c_aa
            /
            wavelength**2
        ).to(
            u.erg
            / u.s
            / u.cm**2
            / u.AA
        )

        return self.normalize_at(
            wavelength,
            flambda,
        )

    # --------------------------------------------------
    # Distance scaling
    # --------------------------------------------------

    def scale_to_distance(
        self,
        distance,
        reference_distance=10*u.pc,
    ):
        """
        Apply inverse-square dilution.

        Useful when spectrum represents
        a flux measured at reference_distance.
        """

        distance = u.Quantity(
            distance
        )

        reference_distance = (
            u.Quantity(
                reference_distance
            )
        )

        scale = (
            reference_distance
            / distance
        )**2

        return self * scale

    # --------------------------------------------------
    # Stellar mass scaling
    # --------------------------------------------------

    def scale_to_stellar_mass(
        self,
        stellar_mass,
        reference_mass=1*u.Msun,
    ):
        """
        Scale SSP spectrum assuming
        linear dependence on stellar mass.
        """

        stellar_mass = (
            u.Quantity(
                stellar_mass
            )
        )

        reference_mass = (
            u.Quantity(
                reference_mass
            )
        )

        return self * (
            stellar_mass
            /
            reference_mass
        )


    def scale_to_absolute_mag(
        self,
        M,
        distance,
        wavelength=5500 * u.AA,
    ):
        """
        Scale spectrum to an absolute AB magnitude M
        observed at a given distance.
    
        Parameters
        ----------
        M : float
            Absolute AB magnitude.
    
        distance : Quantity
            Distance to the object.
    
        wavelength : Quantity
            Reference wavelength for the normalization.
    
        Returns
        -------
        StellarPopSpectrum
        """
    
        distance = (
            u.Quantity(distance)
            .to(u.pc)
        )
    
        m = (
            M
            +
            5.0
            * np.log10(
                distance.value
                / 10.0
            )
        )
    
        return self.scale_to_abmag(
            m,
            wavelength=wavelength,
        )


    def scale_to_surface_brightness(
        self,
        mu,
        wavelength=5500 * u.AA,
    ):
        """
        Normalize the stellar spectrum to a given
        surface brightness.
    
        Parameters
        ----------
        mu : float
            Surface brightness in AB mag/arcsec².
    
        wavelength : Quantity
            Reference wavelength.
    
        Returns
        -------
        StellarSpectrum
        """
    
        wavelength = (
            u.Quantity(wavelength)
            .to(u.AA)
        )
    
        # c expressed in Angstrom/s
        c_aa = (
            2.99792458e18
            * u.AA
            / u.s
        )
    
        # AB system:
        # Fnu = 3631 Jy * 10^(-0.4 mu)
        fnu = (
            3631 * u.Jy
        ) * 10 ** (
            -0.4 * mu
        )
    
        flambda = (
            fnu
            * c_aa
            / wavelength**2
        ).to(
            u.erg
            / u.s
            / u.cm**2
            / u.AA
        )
    
        flambda /= u.arcsec**2
    
        return self.normalize_at(
            wavelength,
            flambda,
        )