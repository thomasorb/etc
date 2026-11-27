from dataclasses import dataclass

import numpy as np
import astropy.units as u

from .spectrum import Spectrum


@dataclass
class Filter:

    center: u.Quantity

    width: u.Quantity

    edge: u.Quantity = 10 * u.nm

    peak_transmission: float = 1.0

    name: str = "Filter"

    def __post_init__(self):

        self.center = (
            u.Quantity(self.center)
            .to(u.nm)
        )

        self.width = (
            u.Quantity(self.width)
            .to(u.nm)
        )

        self.edge = (
            u.Quantity(self.edge)
            .to(u.nm)
        )

    # --------------------------------------------------
    # Transmission curve
    # --------------------------------------------------

    def transmission(
        self,
        wavelength,
    ):

        wavelength = (
            u.Quantity(wavelength)
            .to(u.nm)
        )

        T = np.zeros(
            wavelength.shape
        )

        core_min = (
            self.center
            - self.width/2
        )

        core_max = (
            self.center
            + self.width/2
        )

        wing_min = (
            core_min
            - self.edge
        )

        wing_max = (
            core_max
            + self.edge
        )

        #
        # Flat region
        #
        mask = (
            (wavelength >= core_min)
            &
            (wavelength <= core_max)
        )

        T[mask] = self.peak_transmission

        #
        # Blue edge
        #
        mask = (
            (wavelength >= wing_min)
            &
            (wavelength < core_min)
        )

        x = (
            (wavelength[mask] - wing_min)
            / self.edge
        ).value

        T[mask] = (
            self.peak_transmission
            * 0.5
            * (
                1
                -
                np.cos(
                    np.pi * x
                )
            )
        )

        #
        # Red edge
        #
        mask = (
            (wavelength > core_max)
            &
            (wavelength <= wing_max)
        )

        x = (
            (wing_max - wavelength[mask])
            / self.edge
        ).value

        T[mask] = (
            self.peak_transmission
            * 0.5
            * (
                1
                -
                np.cos(
                    np.pi * x
                )
            )
        )

        return T

    # --------------------------------------------------
    # Apply to spectrum
    # --------------------------------------------------

    def apply(
        self,
        spectrum,
    ):

        T = self.transmission(
            spectrum.wavelength
        )

        return spectrum * T

    # --------------------------------------------------
    # Crop useful domain
    # --------------------------------------------------

    @property
    def min_wavelength(self):

        return (
            self.center
            - self.width/2
            - self.edge
        )

    @property
    def max_wavelength(self):

        return (
            self.center
            + self.width/2
            + self.edge
        )

    def crop(
        self,
        spectrum,
    ):

        return spectrum.crop(
            self.min_wavelength,
            self.max_wavelength,
        )


SN1 = Filter(
    name="SN1",
    center=372*u.nm,
    width=40*u.nm,
)

SN2 = Filter(
    name="SN2",
    center=486*u.nm,
    width=35*u.nm,
)

SN3 = Filter(
    name="SN3",
    center=656*u.nm,
    width=30*u.nm,
)

H_ALPHA = Filter(
    name="Halpha",
    center=656.3*u.nm,
    width=20*u.nm,
)