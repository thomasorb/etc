from dataclasses import dataclass, field

import numpy as np

import astropy.units as u
from astropy.constants import h, c

from .spectrum import Spectrum
from .interferogram import Interferogram, fts_sampling, FWHM_SINC_COEFF
from .filter import Filter

LAMBDA_HALPHA = 6562.8 * u.AA


@dataclass
class Interferometer:

    throughput: float

    R_halpha: float

    filter: Filter

    pixel_size: u.Quantity

    modulation_efficiency: float = 1.0

    name: str = "Interferometer"

    # --- ajouts ---------------------------------------------------------
    # ZPD à N * zpd_fraction (ORB : 0.2) ; 0 = interférogramme unilatéral
    zpd_fraction: float = 0.2

    # rms par pas (déjà sommé sur les pixels intégrés)
    read_noise: u.Quantity = field(default_factory=lambda: 0.0 * u.electron)

    # None : ordre maximal compatible avec la bande ; 0 : cas idéal
    # (échantillonnage à sigma_N = nyquist_margin * sigma_max)
    order: int | None = None
    nyquist_margin: float = 1.05  # utilisé seulement si ordre 0

    def __post_init__(self):

        self.pixel_size = u.Quantity(self.pixel_size).to(u.arcsec)
        self.read_noise = u.Quantity(self.read_noise, u.electron)

    @property
    def pixel_area(self):

        return self.pixel_size**2

    # ==================================================
    # Échantillonnage de l'interférogramme
    # ==================================================

    @property
    def opd_max(self):
        """OPD maximal pour que la FWHM de la raie sinc vaille lambda0 / R.

        FWHM_sigma = 1.2067 / (2 OPD_max)  =>  OPD_max = 1.2067 R / (2 sigma0)
        (même définition de R que Spectrograph : FWHM = lambda0 / R).
        """
        sigma0 = (1 / LAMBDA_HALPHA).to(u.cm**-1)

        return (FWHM_SINC_COEFF * self.R_halpha / (2 * sigma0)).to(u.cm)

    @property
    def sampling(self):
        """(ordre, pas OPD, nombre de pas, indice ZPD)."""
        sigma_min = (1 / self.filter.max_wavelength).to(u.cm**-1)
        sigma_max = (1 / self.filter.min_wavelength).to(u.cm**-1)

        return fts_sampling(
            sigma_min,
            sigma_max,
            self.opd_max,
            zpd_fraction=self.zpd_fraction,
            order=self.order,
            nyquist_margin=self.nyquist_margin,
        )

    # ==================================================
    # Flux -> electrons (par bin spectral, exposition totale)
    # ==================================================

    def detected_spectrum(
        self,
        scene,
        telescope,
        exposure_time,
    ):
        """Électrons par bin en lambda sur la bande du filtre.

        L'efficacité de modulation n'est PAS appliquée ici : elle ne
        réduit que le contraste des franges, pas le niveau DC qui fixe
        le bruit de photons. Elle est appliquée dans Interferogram.
        """
        exposure_time = u.Quantity(exposure_time).to(u.s)

        scene = self.filter.crop(scene)
        scene = self.filter.apply(scene)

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
            flux=electrons.value * u.electron,
            native_fwhm=None,
            meta={
                "instrument": self.name,
                "filter": self.filter.name,
                "R": self.R_halpha,
            },
        )

    @staticmethod
    def _to_sigma_density(spec):
        """Électrons par bin en lambda -> densité en électrons / cm-1.

        Conserve le nombre d'électrons (et non la densité par Å).
        """
        lam_edges = spec.pixel_edges().to(u.cm)
        sig_edges = (1 / lam_edges).to(u.cm**-1)
        dsig = -np.diff(sig_edges)  # > 0 (lambda croît -> sigma décroît)

        sigma = (1 / spec.wavelength.to(u.cm)).to(u.cm**-1)
        density = spec.flux.value / dsig.value  # électrons par cm-1

        return Spectrum(
            wavelength=sigma[::-1],
            flux=density[::-1] * (u.electron * u.cm),
        )

    # ==================================================
    # Scene -> Interferogram
    # ==================================================

    def make_interferogram(
        self,
        scene,
        telescope,
        exposure_time,
    ):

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
                "filter": self.filter.name,
                "R": self.R_halpha,
                "texp": u.Quantity(exposure_time).to(u.s),
            },
        )

    # ==================================================
    # Interferogram -> Spectrum (électrons par bin, lambda uniforme)
    # ==================================================

    def reconstruct(self, interferogram, mertz=True):

        spec_sigma = interferogram.get_spectrum(mertz=mertz)

        # électrons par bin -> densité par cm-1 -> densité par cm (lambda)
        df = (interferogram.nyquist / interferogram.size).to_value(u.cm**-1)

        density_sigma = Spectrum(
            wavelength=spec_sigma.wavelength,
            flux=(spec_sigma.flux.value / df) * (u.electron * u.cm),
        )

        density_lam = density_sigma.to_wavelength(u.AA)

        # grille lambda uniforme sur la bande du filtre, au pas natif
        lam_min = self.filter.min_wavelength.to(u.AA)
        lam_max = self.filter.max_wavelength.to(u.AA)

        dlam0 = (LAMBDA_HALPHA**2 * df * u.cm**-1).to(u.AA)
        n = int(np.ceil(((lam_max - lam_min) / dlam0).decompose().value))

        edges = np.linspace(lam_min.value, lam_max.value, n + 1) * u.AA
        centers = 0.5 * (edges[:-1] + edges[1:])
        widths = np.diff(edges)

        rebinned = density_lam.rebin_to_grid(centers)

        electrons = (rebinned.flux * widths).to(u.electron)

        meta = dict(spec_sigma.meta)
        meta.update(
            {
                "reconstructed": True,
                "filter": self.filter.name,
                "R": self.R_halpha,
                "n_steps": interferogram.size,
            }
        )

        return Spectrum(
            wavelength=centers,
            flux=electrons,
            native_fwhm=(LAMBDA_HALPHA**2 * spec_sigma.native_fwhm).to(u.AA),
            meta=meta,
        )

    # ==================================================
    # Observation complète
    # ==================================================

    def observe(
        self,
        scene,
        telescope,
        exposure_time,
        noise=False,
        rng=None,
    ):
        """noise=False : spectre attendu (comme Spectrograph.observe).

        noise=True : réalisation Poisson + bruit de lecture. Dans les deux
        cas meta['noise_rms'] donne le bruit rms par bin (électrons).
        """
        interf = self.make_interferogram(scene, telescope, exposure_time)

        if noise:
            interf = interf.add_noise(read_noise=self.read_noise, rng=rng)
        elif self.read_noise.value > 0:
            # bruit de lecture pris en compte dans meta['noise_rms'] même sans tirage
            var = np.clip(interf.signal.value, 0, None) + self.read_noise.value**2
            interf = interf._clone(variance=var * u.electron**2)

        return self.reconstruct(interf)