"""
Ciel nocturne : `SkySpectrum` (ESO SkyCalc, Paranal) et ciels préréglés (`preset`, `PRESETS`).

Un seul modèle mesuré est disponible : ESO SkyCalc pour Paranal (data/sky/dark.fits et grey.fits :
masse d'air 1, PWV 3,5 mm, flux solaire 130 sfu ; raies OH résolues à 0,03 Å). Les autres ciels en sont
déduits par des facteurs sur le continuum (rouge / bleu, frontière SPLIT_NM) et sur les raies OH.

PRESETS est la seule table de ciels : `preset(nom)` et `Simulation(sky=nom)` la lisent toutes deux.
Les clés extinction et airmass ne servent qu'à Simulation (extinction des raies de la cible).
"""
from __future__ import annotations

from pathlib import Path

import contextlib
import copy
import io
import warnings

import numpy as np
import astropy.units as u
from astropy.io import fits

from .spectrum import Spectrum
from astropy.constants import h, c

SPLIT_NM = 580.0                      # frontière rouge / bleu (continuum, extinction)


def _gray(dmag):
    """Décalage gris de dmag mag/arcsec² (négatif = plus brillant) : facteur sur tout le ciel."""
    k = 10 ** (-0.4 * dmag)
    return dict(base="dark", continuum_scale=[k, k], lines_scale=k)


PRESETS = {
    # ciels du plan de recherche (continu ×, raies OH inchangées) et extinction des raies de la cible
    # extinction : courbe d'ORB (« orb:FICHIER », voir etc.orb_data) ou [k_rouge, k_bleu]
    "omm_reference": dict(base="dark", continuum_scale=[1.41, 1.6], lines_scale=1.0,
                          extinction="orb:MEGANTIC.atm_ext.hdf5", airmass=1.3),   # 0,15 / 0,22
    "omm_zenith": dict(base="dark", continuum_scale=[1.17, 1.29], lines_scale=1.0,
                       extinction="orb:MEGANTIC.atm_ext.hdf5", airmass=1.0),
    "maunakea_dark": dict(base="dark", continuum_scale=[0.89, 0.89], lines_scale=1.0,
                          extinction="orb:MAUNA_KEA.atm_ext.hdf5", airmass=1.2),
    "paranal_dark": dict(base="dark", continuum_scale=[1.0, 1.0], lines_scale=1.0,
                         extinction=[0.0, 0.0], airmass=1.0),
    # sites par décalage gris (ancien etc.skies, énoncé B5) : HYPOTHÈSES, sauf Paranal
    "paranal": _gray(0.0),            # mesuré (ESO SkyCalc)
    "mauna_kea": _gray(0.0),          # hypothèse : identique à Paranal (pas de modèle disponible)
    "calar_alto": _gray(-0.4),        # hypothèse : Paranal + 0,4 mag/arcsec² plus brillant
    "omm": _gray(-1.0),               # hypothèse : Paranal + 1 mag/arcsec² plus brillant (énoncé B5)
}
NOTES = {
    "paranal": "mesuré (ESO SkyCalc)",
    "mauna_kea": "hypothèse : identique à Paranal (pas de modèle disponible)",
    "calar_alto": "hypothèse : Paranal + 0,4 mag/arcsec² plus brillant",
    "omm": "hypothèse : Paranal + 1 mag/arcsec² plus brillant (énoncé B5)",
    "omm_reference": "plan de recherche : Paranal sombre, continu x1,41 (rouge) / x1,6 (bleu)",
    "omm_zenith": "mesures SQM / TESS-W : continu x1,17 (rouge) / x1,29 (bleu)",
}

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


# ======================================================================
# Ciels préréglés
# ======================================================================
def build(base="dark", continuum_scale=1.0, lines_scale=1.0, crop=None, **_):
    """Ciel SkyCalc `base` ('dark' | 'grey') en densité d'énergie (erg/s/cm²/Å/arcsec²), continuum
    multiplié par continuum_scale (nombre ou [rouge, bleu], frontière SPLIT_NM) et raies OH par
    lines_scale. crop : (λmin, λmax) Quantity. Les autres clés (extinction, airmass) sont ignorées."""
    with contextlib.redirect_stdout(io.StringIO()), warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sky = SkySpectrum.load(base)
        lines = sky.components["airglow_lines"]
        lam_nm = sky.wavelength.to_value(u.nm)
        cs = continuum_scale
        cr, cb = (float(cs), float(cs)) if np.isscalar(cs) else (float(cs[0]), float(cs[1]))
        cont = np.where(lam_nm > SPLIT_NM, cr, cb)
        sky = sky._clone(flux=float(lines_scale) * lines + cont * (sky.flux - lines))
        sky = sky.to_energy_flux()
    if crop is not None:
        from .common import crop_to_bandwidth
        sky = crop_to_bandwidth(sky, crop)
    return sky


def preset(name="paranal", moon=None, crop=None):
    """Ciel préréglé de PRESETS ; moon ('dark' | 'grey') remplace la base SkyCalc."""
    if name not in PRESETS:
        raise ValueError(f"ciel inconnu {name!r} ({', '.join(PRESETS)})")
    spec = dict(PRESETS[name])
    if moon is not None:
        spec["base"] = moon
    out = build(crop=crop, **spec)
    out.meta["sky_preset"] = name
    out.meta["hypothese_ciel"] = NOTES.get(name, "")
    return out
