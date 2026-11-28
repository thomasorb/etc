from __future__ import annotations

from pathlib import Path

import copy

import astropy.units as u
from astropy.io import fits

from .spectrum import Spectrum
from astropy.constants import h, c

class SkySpectrum(Spectrum):
    """
    ESO SkyCalc spectrum.

    The main spectrum corresponds to the total sky
    emission ("flux" column).

    Additional emission and transmission components
    are stored in metadata.
    """

    DATA_DIR = (
        Path(__file__).parent
        / "data"
        / "sky"
    )

    # ==========================================================
    # Constructors
    # ==========================================================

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

        # ------------------------------------------------------
        # Wavelength
        # ------------------------------------------------------

        wavelength_unit = u.Unit(
            columns["lam"].unit
        )

        wavelength = (
            table["lam"]
            * wavelength_unit
        )

        # ------------------------------------------------------
        # Flux unit
        # ------------------------------------------------------

        flux_unit = u.Unit(
            columns["flux"].unit
        )

        flux = (
            table["flux"]
            * flux_unit
        )

        # ------------------------------------------------------
        # Sky emission components
        # ------------------------------------------------------

        component_columns = {
            "moon": "flux_sml",
            "stars": "flux_ssl",
            "zodiacal": "flux_zl",
            "thermal_ice": "flux_tie",
            "thermal_mirror": "flux_tme",
            # SkyCalc : flux_ael = raies d'émission atmosphérique (OH, O2...),
            # flux_arc = continu résiduel d'airglow (noms inversés avant le 2026-11-28)
            "airglow_lines": "flux_ael",
            "airglow_continuum": "flux_arc",
        }

        components = {}

        for name, column in component_columns.items():

            if column not in table.names:
                continue

            components[name] = (
                table[column]
                * flux_unit
            )

        # ------------------------------------------------------
        # Atmospheric transmission terms
        # ------------------------------------------------------

        transmission_columns = [
            "trans",
            "trans_ma",
            "trans_o3",
            "trans_rs",
            "trans_ms",
        ]

        transmission = {}

        for column in transmission_columns:

            if column not in table.names:
                continue

            transmission[column] = (
                table[column]
                * u.dimensionless_unscaled
            )

        # ------------------------------------------------------
        # Metadata
        # ------------------------------------------------------

        meta = {
            "source": "ESO SkyCalc",
            "filename": str(filename),
            "header": dict(header),
            "components": components,
            "transmission_curves": transmission,
        }

        return cls(
            wavelength=wavelength,
            flux=flux,
            native_fwhm=None,
            meta=meta,
        )

    # ==========================================================
    # Library access
    # ==========================================================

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
    def dark(cls):

        return cls.load(
            "dark"
        )

    @classmethod
    def grey(cls):

        return cls.load(
            "grey"
        )

    @classmethod
    def bright(cls):

        return cls.load(
            "bright"
        )

    # ==========================================================
    # Components
    # ==========================================================

    @property
    def components(self):

        return self.meta[
            "components"
        ]

    @property
    def transmission_curves(self):

        return self.meta[
            "transmission_curves"
        ]

    def component(
        self,
        name,
    ):

        if name not in self.components:

            raise KeyError(
                f"Unknown component '{name}'"
            )

        return Spectrum(
            wavelength=self.wavelength.copy(),
            flux=self.components[name],
            native_fwhm=None,
            meta=copy.deepcopy(
                self.meta
            ),
        )

    # ----------------------------------------------------------
    # Sky emission shortcuts
    # ----------------------------------------------------------

    @property
    def moon(self):

        return self.component(
            "moon"
        )

    @property
    def stars(self):

        return self.component(
            "stars"
        )

    @property
    def zodiacal(self):

        return self.component(
            "zodiacal"
        )

    @property
    def thermal_ice(self):

        return self.component(
            "thermal_ice"
        )

    @property
    def thermal_mirror(self):

        return self.component(
            "thermal_mirror"
        )

    @property
    def airglow_continuum(self):

        return self.component(
            "airglow_continuum"
        )

    @property
    def airglow_lines(self):

        return self.component(
            "airglow_lines"
        )

    # ==========================================================
    # Transmission curves
    # ==========================================================

    def transmission_spectrum(
        self,
        name="trans",
    ):

        curves = (
            self.transmission_curves
        )

        if name not in curves:

            raise KeyError(
                f"Unknown transmission '{name}'"
            )

        return Spectrum(
            wavelength=self.wavelength.copy(),
            flux=curves[name],
            native_fwhm=None,
            meta=copy.deepcopy(
                self.meta
            ),
        )

    @property
    def transmission(self):

        return self.transmission_spectrum(
            "trans"
        )

    # ==========================================================
    # Representation
    # ==========================================================

    def __repr__(self):

        return (
            f"SkySpectrum("
            f"{self.size:,} points, "
            f"{self.wmin:.2f} - "
            f"{self.wmax:.2f}, "
            f"{len(self.components)} components)"
        )


    def to_energy_flux(self):

        wavelength = self.wavelength.to(u.m)
    
        photon_energy = (
            h * c / wavelength
        ).to(u.erg)
    
        # retirer explicitement l'unité "ph"
        photon_flux = (
            self.flux.value
            *
            u.ph
            /
            (
                u.s
                * u.um
                * u.m**2
                * u.arcsec**2
            )
        )
    
        energy_flux = (
            photon_flux.value
            * photon_energy
            /
            (
                u.s
                * u.um
                * u.m**2
                * u.arcsec**2
            )
        )
    
        energy_flux = energy_flux.to(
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

        import numpy as np
        print(self.flux[0])

        print(photon_energy[0])

        print(
            self.flux[0].value
            * photon_energy[0]
        )

        idx = np.argmin(
            np.abs(
                self.wavelength.to_value(u.AA)
                - 20000
            )
        )
        
        print(
            energy_flux[idx]
        )

        print(self.flux[idx])
        print(photon_energy[idx])
        print(energy_flux[idx])
    
        return self._clone(
            flux=energy_flux
        )