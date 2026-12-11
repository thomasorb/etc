"""
Spectrographe dispersif (fente, IFU, fibres), un élément spatial, résolution constante en Å.

Pour une simulation complète (ciel, cible, SNR, figures), passer par
`Simulation(..., instrument={"kind": "spectrograph", ...})` ou le préréglage `lvm`.
"""
from astropy.constants import h, c
import astropy.units as u
import numpy as np

from .spectrum import Spectrum
from .detector import Detector
from .common import LAMBDA_HALPHA, crop_to_bandwidth


class Spectrograph:
    """Spectrographe à fente / IFU, un pixel spatial.

    throughput : transmission globale (scalaire) ; R_halpha : λ/FWHM à Hα (la FWHM en Å
    est constante sur la bande : FWHM = 6562,8 Å / R_halpha) ; bandwidth : (λmin, λmax) ;
    pixel_size : côté de l'élément (arcsec) avant binning logiciel n×n.

    Un bin spectral = un pixel du détecteur = une lecture. Le temps
    d'intégration `exposure_time` est le temps TOTAL (une seule pose).

    Bruit (référé à l'entrée, voir detector.py) :
        var = F² (signal + dark) + (bias / G)²
    avec F² = 2 pour un EMCCD (gain stochastique), 1 sinon.
    Le bruit de photons est donc bien inclus : meta['noise'].
    (Avant : seul le spectre attendu était retourné, sans aucun bruit.)
    """

    def __init__(self, throughput, R_halpha, bandwidth, pixel_size, name="Spectrograph",
                 detector=None, binning=1):
        self.throughput = float(throughput)
        self.R_halpha = float(R_halpha)
        self.bandwidth = bandwidth
        self.pixel_size = u.Quantity(pixel_size).to(u.arcsec)
        self.name = name
        self.binning = int(binning)  # binning logiciel n x n
        self.detector = Detector() if detector is None else detector

    @property
    def pixel_area(self):
        pix = u.Quantity(self.pixel_size).to(u.arcsec)
        return (pix * getattr(self, "binning", 1)) ** 2

    def fwhm_at(self, wavelength=LAMBDA_HALPHA):
        """FWHM constante en Å (approximation de votre spectral_grid)."""
        return (LAMBDA_HALPHA / self.R_halpha).to(u.AA)

    def spectral_grid(self, wavelength):
        """Grille spectrale instrumentale (résolution constante en Å)."""
        lam_min = wavelength.min()
        lam_max = wavelength.max()

        dlam = LAMBDA_HALPHA / self.R_halpha

        n = int(np.ceil(((lam_max - lam_min) / dlam).decompose().value))

        return np.linspace(lam_min.value, lam_max.value, n) * lam_min.unit

    def observe(self, scene, telescope, exposure_time, noise=False, rng=None):
        """Spectre en électrons par bin.

        noise=False : spectre attendu ; noise=True : une réalisation
        (Poisson, gain EM stochastique, bias). Dans les deux cas
        meta['noise'] = bruit rms par bin (e-, analytique).
        """
        exposure_time = u.Quantity(exposure_time).to(u.s)

        # 1) dégrader à la résolution instrumentale
        fwhm = self.fwhm_at()
        obs_scene = scene.convolve_constant_fwhm(fwhm)

        # 2) ne garder que la bande passante
        obs_scene = crop_to_bandwidth(obs_scene, getattr(self, "bandwidth", None))

        # 3) grille instrumentale + rebinning conservatif
        new_wave = self.spectral_grid(obs_scene.wavelength)
        obs_scene = obs_scene.rebin_flux_conserving(new_wave)

        # 4) largeur de chaque bin
        dlam = np.diff(obs_scene.pixel_edges())

        # 5) flux reçu par pixel spatial, collecte
        energy_flux = obs_scene.flux * self.pixel_area

        collected_flux = (
            energy_flux
            * telescope.collecting_area
            * telescope.throughput
            * self.throughput
        )

        # 6) énergie -> photons -> électrons attendus par bin
        energy_bin = collected_flux * dlam * exposure_time
        photon_energy = (h * c / obs_scene.wavelength).to(u.erg)
        electrons = (energy_bin / photon_energy).decompose().value
        electrons = electrons * self.detector.detection_efficiency

        # 7) bruit
        var = self.detector.variance(electrons, exposure_time, n_pixels=self.binning**2)
        sigma = np.sqrt(var)

        flux = electrons
        if noise:
            flux = self.detector.sample(electrons, exposure_time, rng, n_pixels=self.binning**2)

        return Spectrum(
            wavelength=obs_scene.wavelength,
            flux=flux * u.electron,
            native_fwhm=fwhm,
            meta={
                "instrument": self.name,
                "texp": exposure_time,
                "R": self.R_halpha,
                "noise": sigma * u.electron,
            },
        )
