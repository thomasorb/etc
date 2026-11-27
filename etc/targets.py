"""
Cibles de test pour la comparaison spectro IFU / IFTS, reliées aux trois
questions scientifiques du dossier :

  Q1  rétroaction stellaire et restes de supernova
  Q2  rôle du gaz dans l'évolution des galaxies (SIGNALS, galaxies en interaction)
  Q3  structures diffuses à faible brillance surfacique (halos, filaments, CGM)

Les valeurs de brillance, continu, dispersion de vitesse, binning et temps sont
des ORDRES DE GRANDEUR de départ à ajuster (références à vérifier avant de les
citer dans le dossier). Brillances en Halpha intégré, erg/s/cm2/arcsec2.
"""

from dataclasses import dataclass, field

import astropy.units as u

SB = u.erg / u.s / u.cm**2 / u.arcsec**2

# raies (Å, repos) des constructeurs de emission.py
HII_LINES = [4861.33, 4958.91, 5006.84, 6300.30, 6548.05, 6562.80,
             6583.45, 6716.44, 6730.82]
SNR_LINES = [4861.33, 6300.30, 6548.05, 6562.80, 6583.45, 6716.44, 6730.82]

# filtres : (nom, (lambda_min, lambda_max) Å au repos)
F_NARROW = ("Ha+[NII] 90A", (6525.0, 6615.0))
F_SN3 = ("SN3 340A", (6480.0, 6820.0))
F_SII = ("[SII] 90A", (6675.0, 6765.0))


@dataclass
class Target:
    name: str
    question: str                 # Q1 / Q2 / Q3
    kind: str                     # 'hii' | 'snr'
    halpha_sb: float              # erg/s/cm2/arcsec2
    sigma_kms: float
    distance_pc: float
    binning: int
    T_hours: float
    R: float = 3000.0
    continuum_mag: float | None = None   # SB du continu stellaire (mag/arcsec2)
    z: float = 0.0
    filters: tuple = (F_NARROW, F_SN3)
    note: str = ""
    map_arcmin2: float = 1.0      # aire a cartographier (arcmin2)

    @property
    def lines(self):
        return HII_LINES if self.kind == "hii" else SNR_LINES

    @property
    def T(self):
        return self.T_hours * 3600 * u.s


TARGETS = [
    # ---------------- Q1 : rétroaction / SNR ----------------
    Target("SNR galactique, filament brillant", "Q1", "snr", 1e-15, 80,
           2000, 2, 0.5, note="type Cygnus Loop / Vela, d = 2 kpc", map_arcmin2=20),
    Target("SNR galactique, émission diffuse faible", "Q1", "snr", 5e-17, 80,
           2000, 4, 3, note="coquille faible / précurseur radiatif", map_arcmin2=60),
    # ---------------- Q2 : gaz et galaxies ----------------
    Target("Région HII brillante (SIGNALS, 8 Mpc)", "Q2", "hii", 5e-16, 20,
           8e6, 2, 1, continuum_mag=20.5, map_arcmin2=50),
    Target("HII faible / DIG (SIGNALS, 8 Mpc)", "Q2", "hii", 2e-17, 30,
           8e6, 4, 2, continuum_mag=22.5, map_arcmin2=50),
    Target("Queue de marée, galaxies en interaction (z=0.01)", "Q2", "hii",
           3e-17, 25, 43e6, 4, 3, continuum_mag=24.0, z=0.01, map_arcmin2=15),
    # ---------------- Q3 : faible brillance ----------------
    Target("Filament d'amas (type NGC 1275, z=0.0176)", "Q3", "hii",
           2e-17, 50, 75e6, 4, 3, continuum_mag=23.5, z=0.0176,
           note="rapports de raies HII utilisés comme proxy (LINER réel)", map_arcmin2=20),
    Target("Halo / CGM proche, brillance extrême", "Q3", "hii", 2e-18, 40,
           10e6, 10, 10, continuum_mag=25.0,
           note="halo étendu", map_arcmin2=100),
]
