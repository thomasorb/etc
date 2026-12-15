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

    @classmethod
    def from_orb(cls, instrument, throughput=1.0, name=None):
        """Télescope d'une configuration d'instrument d'ORB : surface collectrice MIR_SURFACE
        (ex. Telescope.from_orb("thesee") : OMM, 15 217 cm²). La réflectivité des miroirs
        (MIR_TRANSMISSION_FILE²) est une courbe : orb_data.curve("orb:MIR_TRANSMISSION_FILE^2", λ, instrument)."""
        from . import orb_data
        return cls(collecting_area=orb_data.collecting_area(instrument), throughput=throughput,
                   name=name or orb_data.config_value(instrument, "TELESCOPE_NAME"))
