import astropy.units as u
import numpy as np

from etc.stellar import StellarSpectrum
from etc.sky import SkySpectrum
from etc.emission import EmissionLineSpectrum
from etc.telescope import Telescope
from etc.spectrograph import Spectrograph
from etc.interferometer import Interferometer
from etc.detector import Detector
from etc.snr import compare_snr, monte_carlo_snr

# ---------------------------------------------------------------- scène
sky = SkySpectrum.dark().to_energy_flux()

stellar = StellarSpectrum.old_population().scale_to_surface_brightness(19)

SB = u.erg / u.s / u.cm**2 / u.arcsec**2
hii = EmissionLineSpectrum.hii_region(
    wavelength=sky.wavelength,
    halpha_surface_brightness=3e-16 * SB,
    sigma_velocity=15 * u.km / u.s,
)

scene = sky + stellar + hii

# raies de hii_region (celles qui sont dans la bande sont gardées)
LINES = [4861.33, 4958.91, 5006.84, 6300.30, 6548.05,
         6562.80, 6583.45, 6716.44, 6730.82] * u.AA

# ---------------------------------------------------------------- setup
cfht = Telescope(collecting_area=8.7 * u.m**2, throughput=0.85)

BAND = (3500 * u.AA, 9000 * u.AA)     # ou un filtre étroit, ex. (6500, 6700)
T = 3600 * u.s                        # temps TOTAL, identique pour les deux

# Détecteur : CCD classique ; pour un EMCCD, emccd_gain=300 par ex.
ccd = Detector(bias_noise=3 * u.electron,
               dark_current=0.001 * u.electron / u.s,
               emccd_gain=None)
# emccd = Detector(bias_noise=40 * u.electron, dark_current=0.001 * u.electron/u.s,
#                  emccd_gain=300)

spectro = Spectrograph(throughput=0.20, R_halpha=3000, bandwidth=BAND,
                       pixel_size=0.3 * u.arcsec, detector=ccd)

fts = Interferometer(throughput=0.15, R_halpha=3000, bandwidth=BAND,
                     pixel_size=0.3 * u.arcsec, detector=ccd)   # même R !

print("FTS :", fts.plan(T))

obs_s = spectro.observe(scene, cfht, T)
obs_f = fts.observe(scene, cfht, T)

rows = compare_snr(LINES, spectro, obs_s, fts, obs_f)

# vérification Monte Carlo sur Hα
# print(monte_carlo_snr(spectro, scene, cfht, T, 6562.8 * u.AA, n=100))
# print(monte_carlo_snr(fts, scene, cfht, T, 6562.8 * u.AA, n=100))
