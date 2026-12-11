"""Exemple minimal de l'API : région HII vue par THÉSÉE en balayage continu, comptage de photons."""
import sys, warnings
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))   # racine du dépôt
import astropy.units as u
from etc.skies import sky
from etc.emission import EmissionLineSpectrum
from etc.telescope import Telescope
from etc.detector import Detector
from etc.fts_modes import ScanningInterferometer
from etc.snr import line_snr_fit

warnings.simplefilter("ignore")
band = (6465 * u.AA, 6862 * u.AA)                         # SN3
ciel = sky("paranal", "dark", crop=band)                   # erg/s/cm²/Å/arcsec²
hii = EmissionLineSpectrum.hii_region(ciel.wavelength, 1e-15 * u.erg / u.s / u.cm**2 / u.arcsec**2)
scene = ciel + hii                                         # même grille : addition directe
tel = Telescope(collecting_area=1.5884 * u.m**2)           # OMM 1,6 m, obscuration 21 % (manuel OMM 1997)

det = Detector.hnu1024("alpha", gain=5000, photon_counting=True)   # 16,7 im/s, CIC, η = 0,91
fts = ScanningInterferometer(
    throughput=0.35, modulation_efficiency=0.90, R_halpha=3500, bandwidth=band,
    pixel_size=0.75 * u.arcsec, binning=4,                  # élément 3″ = 4×4 px de 0,75″
    detector=det, cameras=2, zpd_fraction=0.2, oversample=4,
    order=0, scan_mode="continuous", scan_oversampling=4,   # balayage continu, Nyquist/4
    frame_policy="optimal", fps_max=16.7)

T = 3 * u.h
obs = fts.observe(scene, tel, T)                           # spectre attendu + obs.meta["noise"]
gab = fts.observe(EmissionLineSpectrum.from_lines(ciel.wavelength, [(6562.8 * u.AA, 1e-15 * u.erg / u.s / u.cm**2 / u.arcsec**2)]), tel, T)
snr = line_snr_fit(obs, [gab], [fts.fwhm_at(6562.8 * u.AA)])
print(f"n_pas = {fts.n_steps}, cadence = {obs.meta['frames']}")
print(f"SNR(Hα) en {T} : {snr:.1f}")
