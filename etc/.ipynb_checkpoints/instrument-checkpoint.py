from dataclasses import dataclass

import numpy as np

import astropy.units as u

from astropy.constants import h, c


@dataclass
class Instrument:

    throughput: float

    R_halpha: float

    bandwidth: tuple

    pixel_size: u.Quantity

    name: str = "Instrument"

    def __post_init__(self):

        self.pixel_size = (
            u.Quantity(
                self.pixel_size
            )
            .to(u.arcsec)
        )

    @property
    def pixel_area(self):

        return (
            self.pixel_size**2
        )