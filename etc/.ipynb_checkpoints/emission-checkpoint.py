from __future__ import annotations

import numpy as np

import astropy.units as u
from astropy.constants import c

from .spectrum import Spectrum


class EmissionLineSpectrum(Spectrum):

    #
    # Unité canonique utilisée dans ton ETC
    #
    SURFACE_BRIGHTNESS_UNIT = (
        u.erg
        /
        u.s
        /
        u.cm**2
        /
        u.AA
        /
        u.arcsec**2
    )

    # ==========================================================
    # Generic builder
    # ==========================================================

    @classmethod
    def from_lines(
        cls,
        wavelength,
        lines,
        sigma_velocity=20 * u.km / u.s,
    ):
        """
        Parameters
        ----------
        wavelength : Quantity

        lines : iterable

            [
                (
                    6562.8*u.AA,
                    1e-15*u.erg/u.s/u.cm**2/u.arcsec**2,
                ),
                ...
            ]

        sigma_velocity : Quantity
        """

        wavelength = (
            u.Quantity(wavelength)
            .to(u.AA)
        )

        sigma_velocity = (
            u.Quantity(sigma_velocity)
            .to(u.km / u.s)
        )

        flux = np.zeros(
            wavelength.shape
        ) * cls.SURFACE_BRIGHTNESS_UNIT

        for lam0, line_flux in lines:

            lam0 = (
                u.Quantity(lam0)
                .to(u.AA)
            )

            line_flux = (
                u.Quantity(line_flux)
                .to(
                    u.erg
                    /
                    u.s
                    /
                    u.cm**2
                    /
                    u.arcsec**2
                )
            )

            sigma_lambda = (
                sigma_velocity
                * lam0
                / c.to(
                    u.km / u.s
                )
            ).to(u.AA)

            profile = np.exp(
                -0.5
                * (
                    (
                        wavelength
                        -
                        lam0
                    )
                    /
                    sigma_lambda
                )**2
            )

            profile /= (
                np.sqrt(2*np.pi)
                * sigma_lambda
            )

            #
            # line_flux est intégré sur la raie
            #
            flux += (
                line_flux
                * profile
            ).to(
                cls.SURFACE_BRIGHTNESS_UNIT
            )

        return cls(
            wavelength=wavelength,
            flux=flux,
            native_fwhm=None,
        )

    # ==========================================================
    # HII region
    # ==========================================================

    @classmethod
    def hii_region(
        cls,
        wavelength,
        halpha_surface_brightness,
        sigma_velocity=20*u.km/u.s,
    ):
        """
        HII region case B.

        halpha_surface_brightness
            Flux intégré Hα
            [erg/s/cm²/arcsec²]
        """

        Ha = (
            u.Quantity(
                halpha_surface_brightness
            )
            .to(
                u.erg
                /
                u.s
                /
                u.cm**2
                /
                u.arcsec**2
            )
        )

        lines = [

            (4861.33*u.AA, Ha/2.86),

            (4958.91*u.AA, Ha*1.00/2.86),
            (5006.84*u.AA, Ha*3.00/2.86),

            (6300.30*u.AA, Ha*0.10/2.86),

            (6548.05*u.AA, Ha*0.30/2.86),

            (6562.80*u.AA, Ha),

            (6583.45*u.AA, Ha*0.90/2.86),

            (6716.44*u.AA, Ha*0.40/2.86),
            (6730.82*u.AA, Ha*0.35/2.86),
        ]

        spec = cls.from_lines(
            wavelength=wavelength,
            lines=lines,
            sigma_velocity=sigma_velocity,
        )

        spec.meta["object_type"] = (
            "HII region"
        )

        return spec

    # ==========================================================
    # Planetary nebula
    # ==========================================================

    @classmethod
    def planetary_nebula(
        cls,
        wavelength,
        oiii5007_surface_brightness,
        sigma_velocity=10*u.km/u.s,
    ):

        OIII = (
            u.Quantity(
                oiii5007_surface_brightness
            )
        )

        lines = [

            (4861.33*u.AA, OIII/10),

            (4958.91*u.AA, OIII/3),

            (5006.84*u.AA, OIII),

            (6562.80*u.AA, OIII/4),
        ]

        spec = cls.from_lines(
            wavelength=wavelength,
            lines=lines,
            sigma_velocity=sigma_velocity,
        )

        spec.meta["object_type"] = (
            "Planetary nebula"
        )

        return spec

    # ==========================================================
    # AGN narrow-line region
    # ==========================================================

    @classmethod
    def agn_nlr(
        cls,
        wavelength,
        oiii5007_surface_brightness,
        sigma_velocity=150*u.km/u.s,
    ):

        OIII = (
            u.Quantity(
                oiii5007_surface_brightness
            )
        )

        lines = [

            (4861.33*u.AA, OIII/5),

            (4958.91*u.AA, OIII/3),

            (5006.84*u.AA, OIII),

            (6548.05*u.AA, OIII/8),

            (6562.80*u.AA, OIII/3),

            (6583.45*u.AA, OIII/4),
        ]

        spec = cls.from_lines(
            wavelength=wavelength,
            lines=lines,
            sigma_velocity=sigma_velocity,
        )

        spec.meta["object_type"] = (
            "AGN NLR"
        )

        return spec

    # ==========================================================
    # Supernova remnant
    # ==========================================================

    @classmethod
    def supernova_remnant(
        cls,
        wavelength,
        halpha_surface_brightness,
        sigma_velocity=80*u.km/u.s,
    ):

        Ha = (
            u.Quantity(
                halpha_surface_brightness
            )
        )

        lines = [

            (4861.33*u.AA, Ha/4),

            (6300.30*u.AA, Ha/2),

            (6548.05*u.AA, Ha/3),

            (6562.80*u.AA, Ha),

            (6583.45*u.AA, Ha),

            (6716.44*u.AA, Ha*0.8),

            (6730.82*u.AA, Ha*0.8),
        ]

        spec = cls.from_lines(
            wavelength=wavelength,
            lines=lines,
            sigma_velocity=sigma_velocity,
        )

        spec.meta["object_type"] = (
            "SNR"
        )

        return spec