"""
Ciels prédéfinis (B5). Nouveau module ; SkySpectrum est inchangé.

Un seul modèle mesuré est disponible : ESO SkyCalc pour Paranal
(etc/data/sky/dark.fits et grey.fits : masse d'air 1, PWV 3,5 mm, flux
solaire 130 sfu ; raies OH résolues à 0,03 Å). Les autres sites en sont
déduits par un décalage gris en mag/arcsec² (HYPOTHÈSES à remplacer par des
mesures) :
  paranal     0      (référence)
  mauna_kea   0      sans mesure ; ciel sombre comparable à Paranal
  calar_alto  -0,4   ciel un peu plus brillant (hypothèse)
  omm         -1,0   Mont-Mégantic : ciel sombre + 1 mag/arcsec² (énoncé B5)
Lune : 'dark' ou 'grey' (fichiers SkyCalc existants). Masse d'air : non
paramétrable (fichiers à masse d'air 1) ; voir A8.
"""

import contextlib
import io
import warnings

import astropy.units as u

from .sky import SkySpectrum
from .common import crop_to_bandwidth

OFFSET_MAG = {"paranal": 0.0, "mauna_kea": 0.0, "calar_alto": -0.4, "omm": -1.0}
HYPOTHESES = {
    "paranal": "mesuré (ESO SkyCalc)",
    "mauna_kea": "hypothèse : identique à Paranal (pas de modèle disponible)",
    "calar_alto": "hypothèse : Paranal + 0,4 mag/arcsec² plus brillant",
    "omm": "hypothèse : Paranal + 1 mag/arcsec² plus brillant (énoncé B5)",
}


def sky(site="paranal", moon="dark", crop=None):
    """Ciel en densité d'énergie (erg/s/cm²/Å/arcsec²) pour un site."""
    if site not in OFFSET_MAG:
        raise ValueError(f"site inconnu : {site} ({', '.join(OFFSET_MAG)})")
    with contextlib.redirect_stdout(io.StringIO()), warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = SkySpectrum.load(moon).to_energy_flux()
    if crop is not None:
        s = crop_to_bandwidth(s, crop)
    k = 10 ** (-0.4 * OFFSET_MAG[site])
    out = s._clone(flux=s.flux * k)
    out.meta["site"] = site
    out.meta["hypothese_ciel"] = HYPOTHESES[site]
    return out
