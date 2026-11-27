"""
Cas scientifiques et instruments de la figure 1 du programme de recherche
(candidature Université Laval), dans l'ordre des questions du 3 pages :

  Q1  Comment l'environnement des amas transforme-t-il le gaz des galaxies ?
  Q2  Comment la rétroaction stellaire façonne-t-elle le milieu interstellaire ?
  Q3  Que révèlent les structures diffuses de faible brillance de surface ?
  C   Objet de recherche propre : la nébuleuse du Crabe

ATTENTION : dans etc/targets.py la numérotation est différente
(Q1 = SNR, Q2 = galaxies, Q3 = diffus). Ici on suit le 3 pages.

Brillances : Hα intégré, erg/s/cm²/arcsec². Ce sont des ORDRES DE GRANDEUR
de départ (à vérifier avant de les citer), repris de etc/targets.py quand la
cible y existait.
"""

from dataclasses import dataclass

import astropy.units as u

SB = u.erg / u.s / u.cm**2 / u.arcsec**2

# filtres : (nom court, (lambda_min, lambda_max) Å au repos)
F_NARROW = ("Hα+[N II] 9 nm", (6525.0, 6615.0))
F_SN3 = ("SN3 34 nm", (6480.0, 6820.0))
FILTERS = (F_NARROW, F_SN3)


@dataclass
class Case:
    key: str
    question: str          # Q1 / Q2 / Q3 / C
    name: str              # libellé long (tableau)
    short: str             # libellé court (légende)
    kind: str              # 'hii' | 'snr' (rapports de raies de emission.py)
    halpha_sb: float       # erg/s/cm²/arcsec²
    sigma_kms: float
    distance_pc: float
    z: float
    element_arcsec: float  # élément de résolution visé (binning logiciel)
    T_hours: float         # pose par pointé
    continuum_mag: float | None  # continu stellaire (mag/arcsec²), None = aucun
    size_arcmin: float     # taille typique de la cible (pour le tableau)
    note: str = ""


CASES = [
    # ---------- Q1 : environnement des amas ----------
    Case("jelly", "Q1", "Queues de gaz arraché des galaxies méduses de Persée",
         "Galaxies méduses (Persée)", "hii", 1e-17, 30, 75e6, 0.0179, 2.0, 4,
         24.0, 5, "Roberts+22 ; P. Glasman"),
    Case("n1275", "Q1", "Nébuleuse filamentaire de NGC 1275 (~80 × 50 kpc)",
         "Filaments de NGC 1275", "hii", 2e-17, 50, 75e6, 0.0176, 2.0, 3,
         23.5, 4, "rapports HII en proxy (LINER réel) ; Gendron-Marsolais+18"),
    # ---------- Q2 : rétroaction stellaire ----------
    Case("hii", "Q2", "Régions HII de galaxies proches (≈10 Mpc), avec ALMA",
         "Régions HII (10 Mpc)", "hii", 5e-16, 20, 10e6, 0.0, 1.0, 1,
         20.5, 10, "M. Bureau ; type SIGNALS / PHANGS"),
    Case("dig", "Q2", "Gaz ionisé diffus (DIG) des mêmes galaxies",
         "Gaz ionisé diffus", "hii", 2e-17, 30, 10e6, 0.0, 2.0, 2,
         22.5, 10, ""),
    Case("snr", "Q2", "Restes de supernova galactiques de plusieurs degrés, émission faible",
         "SNR galactiques (faibles)", "snr", 5e-17, 80, 2000, 0.0, 2.0, 3,
         None, 180, "type Cygnus Loop, d = 2 kpc"),
    # ---------- Q3 : faible brillance ----------
    Case("tidal", "Q3", "Queues de marée de galaxies en interaction (z ≈ 0,01)",
         "Queues de marée", "hii", 3e-17, 25, 43e6, 0.01, 4.0, 3,
         24.0, 10, ""),
    Case("halo", "Q3", "Halos ionisés et gaz circumgalactique proche",
         "Halos / CGM", "hii", 2e-18, 40, 10e6, 0.0, 6.0, 10,
         25.0, 30, "empilement multi-nuits"),
    # ---------- objet propre ----------
    Case("crab", "C", "Nébuleuse du Crabe : filaments, cartes 3D de vitesse",
         "Crabe (filaments)", "snr", 2e-15, 30, 2000, 0.0, 1.0, 1,
         None, 7, "σ par composante ; vitesses ±1500 km/s"),
]


@dataclass
class IFTS:
    key: str
    name: str
    area_m2: float           # surface collectrice
    tel_throughput: float
    pixel_arcsec: float      # pixel natif
    fov_arcmin: float        # champ linéaire = √(aire)
    seeing_arcsec: float     # résolution native effective
    R: float
    status: str              # 'existant' | 'proposé' | 'option'
    note: str = ""


IFTS_LIST = [
    IFTS("compact", "iFTS compact (CDK1000)", 0.63, 0.80, 0.60, 40.0, 2.0,
         5000, "proposé", "détecteur ~4k ; 20′ avec l'EMCCD 1k de THÉSÉE"),
    IFTS("thesee", "THÉSÉE (OMM 1,6 m)", 1.9, 0.80, 0.35, 6.0, 1.5, 5000,
         "existant", "EMCCD 1k ; 12′ avec des caméras plus grandes"),
    IFTS("sitelle", "SITELLE (3,5–3,6 m)", 8.7, 0.85, 0.32, 11.0, 0.8, 5000,
         "existant", "CFHT puis Calar Alto"),
]

# Débits instrumentaux (hors télescope) : deux scénarios bornent la région.
#  - 'etc'      : valeurs par défaut du dépôt (run_targets.py), conservatrices.
#  - 'concept'  : hypothèses de l'étude de concept de l'iFTS compact
#                 (iFTS 39 % et IFU type MUSE 25 % au total, télescope 0,80
#                 retiré).
THROUGHPUT = {
    "etc": {"fts": 0.15, "ifu": 0.20},
    "concept": {"fts": 0.39 / 0.80, "ifu": 0.25 / 0.80},
}
