"""
Constantes partagées par les modules de l'ETC.

Importer d'ici plutôt que de recopier les valeurs :

    from .constants import FWHM_SINC_COEFF, LAMBDA_HALPHA
"""

import astropy.units as u

# FWHM d'une raie sinc (interférogramme non apodisé) en nombre d'onde :
#     FWHM_sigma = FWHM_SINC_COEFF / (2 OPD_max)
# Lue dans ORB (orb.constants.FWHM_SINC_COEFF).
from orb.constants import FWHM_SINC_COEFF  # noqa: E402,F401

# Longueurs d'onde de référence (air)
LAMBDA_HALPHA = 6562.8 * u.AA
LAMBDA_OIII = 5006.84 * u.AA

# Balayage continu : suréchantillonnage par défaut du pas de Nyquist
CONTINUOUS_OVERSAMPLING = 2
