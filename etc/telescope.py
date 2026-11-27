from dataclasses import dataclass

import astropy.units as u


@dataclass
class Telescope:

    collecting_area: u.Quantity

    throughput: float = 1.0

    name: str = "Telescope"

    def __post_init__(self):

        self.collecting_area = (
            u.Quantity(
                self.collecting_area
            )
            .to(u.m**2)
        )
