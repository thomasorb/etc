from dataclasses import dataclass, field

import numpy as np

import astropy.units as u
from astropy.constants import h, c

from .spectrum import Spectrum
from .interferogram import Interferogram, fts_sampling, FWHM_SINC_COEFF
from .detector import Detector
from .common import LAMBDA_HALPHA, crop_to_bandwidth


@dataclass
class Interferometer:
    """FTS (Michelson à balayage), un pixel spatial.

    Par défaut : cas idéal de comparaison avec le spectrographe
    (ordre 0, interférogramme unilatéral zpd_index = 0, Nyquist exact,
    pas d'apodisation, efficacité de modulation 1).

    exposure_time (argument de observe) = temps d'intégration TOTAL, le
    même que pour le spectrographe ; chaque pas dure T / n_steps.
    """

    throughput: float

    R_halpha: float

    bandwidth: tuple  # (lambda_min, lambda_max), filtre idéal en créneau

    pixel_size: u.Quantity

    modulation_efficiency: float = 1.0

    name: str = "Interferometer"

    order: int | None = 0  # None : ordre maximal compatible avec la bande

    zpd_fraction: float = 0.0  # 0 : unilatéral ; ORB : 0.2

    nyquist_margin: float = 1.0  # sigma_N = margin * sigma_max (ordre 0 seul.)

    detector: Detector = field(default_factory=Detector)

    # binning logiciel (n x n pixels natifs sommés) : la surface et le
    # nombre de lectures (bias, dark) sont multipliés par n**2
    binning: int = 1

    def __post_init__(self):

        self.pixel_size = u.Quantity(self.pixel_size).to(u.arcsec)

        lo, hi = sorted(u.Quantity(b).to(u.AA).value for b in self.bandwidth)
        self.bandwidth = (lo * u.AA, hi * u.AA)

    @property
    def pixel_area(self):

        return (self.pixel_size * self.binning) ** 2

    # ==================================================
    # OPD max, Nyquist, nombre de pas, temps par pas
    # ==================================================

    @property
    def opd_max(self):
        """OPD pour une FWHM de la raie sinc = lambda0 / R (comme Spectrograph).

        FWHM_sigma = 1.2067 / (2 OPD_max)  =>  OPD_max = 1.2067 R / (2 sigma0)
        """
        sigma0 = (1 / LAMBDA_HALPHA).to(u.cm**-1)

        return (FWHM_SINC_COEFF * self.R_halpha / (2 * sigma0)).to(u.cm)

    @property
    def sampling(self):
        """(ordre, pas OPD, nombre de pas, indice ZPD) déduits de la bande,
        de l'ordre et de la résolution."""
        sigma_min = (1 / self.bandwidth[1]).to(u.cm**-1)
        sigma_max = (1 / self.bandwidth[0]).to(u.cm**-1)

        return fts_sampling(
            sigma_min,
            sigma_max,
            self.opd_max,
            zpd_fraction=self.zpd_fraction,
            order=self.order,
            nyquist_margin=self.nyquist_margin,
        )

    @property
    def n_steps(self):
        return self.sampling[2]

    def exposure_per_step(self, exposure_time):
        """Temps de pose d'un pas : T_total / n_steps."""
        return (u.Quantity(exposure_time).to(u.s) / self.n_steps).to(u.s)

    def fwhm_at(self, wavelength=LAMBDA_HALPHA):
        """FWHM de la raie en longueur d'onde : constante en nombre d'onde,
        donc proportionnelle à lambda**2."""
        lam = u.Quantity(wavelength).to(u.AA)
        _, opd_step, n, zpd = self.sampling
        opd = max(zpd, n - 1 - zpd) * opd_step
        fwhm_sigma = (FWHM_SINC_COEFF / (2 * opd)).to(u.cm**-1)

        return (lam**2 * fwhm_sigma).to(u.AA)

    def plan(self, exposure_time):
        """Récapitulatif de l'échantillonnage pour un temps total donné."""
        order, opd_step, n, zpd = self.sampling
        fwhm = self.fwhm_at(LAMBDA_HALPHA)
        return {
            "order": order,
            "opd_step": opd_step.to(u.nm),
            "opd_max": (max(zpd, n - 1 - zpd) * opd_step).to(u.cm),
            "n_steps": n,
            "zpd_index": zpd,
            "t_step": self.exposure_per_step(exposure_time),
            "R_halpha_effective": (LAMBDA_HALPHA / fwhm).decompose().value,
        }

    # ==================================================
    # Flux -> electrons (par bin en lambda, exposition TOTALE)
    # ==================================================

    def detected_spectrum(self, scene, telescope, exposure_time):
        """Électrons reçus par bin de la scène, sur la bande, pose totale.

        L'efficacité de modulation n'est PAS appliquée ici : elle ne réduit
        que le contraste des franges, pas le niveau DC (bruit de photons).
        """
        exposure_time = u.Quantity(exposure_time).to(u.s)

        scene = crop_to_bandwidth(scene, self.bandwidth)

        dlam = np.diff(scene.pixel_edges())

        energy_flux = scene.flux * self.pixel_area

        collected_flux = (
            energy_flux
            * telescope.collecting_area
            * telescope.throughput
            * self.throughput
        )

        energy_bin = collected_flux * dlam * exposure_time

        photon_energy = (h * c / scene.wavelength).to(u.erg)

        electrons = (energy_bin / photon_energy).decompose()

        return Spectrum(
            wavelength=scene.wavelength,
            flux=electrons.value * self.detector.detection_efficiency
            * u.electron,
            native_fwhm=None,
            meta={"instrument": self.name},
        )

    @staticmethod
    def _to_sigma_density(spec):
        """Électrons par bin en lambda -> densité en électrons / cm-1
        (conserve le nombre d'électrons)."""
        lam_edges = spec.pixel_edges().to(u.cm)
        sig_edges = (1 / lam_edges).to(u.cm**-1)
        dsig = -np.diff(sig_edges)  # > 0

        sigma = (1 / spec.wavelength.to(u.cm)).to(u.cm**-1)
        density = spec.flux.value / dsig.value

        return Spectrum(
            wavelength=sigma[::-1],
            flux=density[::-1] * (u.electron * u.cm),
        )

    # ==================================================
    # Scene -> Interferogram (attendu, sans bruit)
    # ==================================================

    def make_interferogram(self, scene, telescope, exposure_time):

        spec = self.detected_spectrum(scene, telescope, exposure_time)

        order, opd_step, n_steps, zpd_index = self.sampling

        return Interferogram.from_spectrum(
            self._to_sigma_density(spec),
            opd_step=opd_step,
            n_steps=n_steps,
            zpd_index=zpd_index,
            order=order,
            modulation_efficiency=self.modulation_efficiency,
            meta={
                "instrument": self.name,
                "texp": u.Quantity(exposure_time).to(u.s),
            },
        )

    # ==================================================
    # Interferogram -> Spectrum (bins natifs, indépendants)
    # ==================================================

    def reconstruct(self, interferogram, mertz=True):
        """Spectre en électrons par bin natif (bins indépendants).

        L'axe est 1/sigma, sans rééchantillonnage : le bruit de chaque bin
        reste indépendant et meta['noise'] est exact.
        """
        spec = interferogram.get_spectrum(mertz=mertz)

        sigma = spec.wavelength.to_value(u.cm**-1)
        lam = np.zeros_like(sigma)
        ok = sigma > 0
        lam[ok] = (1.0 / sigma[ok] * u.cm).to_value(u.AA)

        lo, hi = (b.to_value(u.AA) for b in self.bandwidth)
        keep = ok & (lam >= lo) & (lam <= hi)

        # sigma croissant -> lambda décroissant : on retourne
        lam = lam[keep][::-1]
        electrons = spec.flux.value[keep][::-1]
        noise_rms = spec.meta["noise_rms"].to_value(u.electron)

        meta = {
            "instrument": self.name,
            "reconstructed": True,
            "order": interferogram.order,
            "n_steps": interferogram.size,
            "texp": interferogram.meta.get("texp"),
            "noise": np.full(lam.shape, noise_rms) * u.electron,
        }

        return Spectrum(
            wavelength=lam * u.AA,
            flux=electrons * u.electron,
            native_fwhm=None,
            meta=meta,
        )

    # ==================================================
    # Observation complète
    # ==================================================

    def observe(self, scene, telescope, exposure_time, noise=False, rng=None):
        """Spectre FTS en électrons par bin (même convention que Spectrograph).

        noise=False : spectre attendu ; noise=True : une réalisation.
        Dans les deux cas meta['noise'] donne le bruit rms par bin (e-).
        """
        exposure_time = u.Quantity(exposure_time).to(u.s)

        interf = self.make_interferogram(scene, telescope, exposure_time)

        t_step = self.exposure_per_step(exposure_time)

        if noise:
            interf = interf.add_noise(self.detector, t_step, rng=rng,
                                      n_pixels=self.binning**2)
        else:
            interf = interf.with_noise_model(self.detector, t_step,
                                             n_pixels=self.binning**2)

        return self.reconstruct(interf)
