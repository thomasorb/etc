from astropy.constants import h, c
import astropy.units as u
import numpy as np

from .spectrum import Spectrum
from .instrument import Instrument


class Spectrograph(Instrument):

    def spectral_grid(
        self,
        wavelength,
    ):
        """
        Instrument spectral grid.

        Constant resolution approximation.
        """

        lam_min = wavelength.min()
        lam_max = wavelength.max()

        dlam = (
            6562.8 * u.AA
            / self.R_halpha
        )

        n = int(
            np.ceil(
                (
                    (lam_max - lam_min)
                    /
                    dlam
                ).decompose().value
            )
        )

        return np.linspace(
            lam_min.value,
            lam_max.value,
            n,
        ) * lam_min.unit

    def observe(
        self,
        scene,
        telescope,
        exposure_time,
    ):

        exposure_time = (
            u.Quantity(
                exposure_time
            )
            .to(u.s)
        )

        #
        # 1) Dégrader à la résolution instrumentale
        #
        fwhm = (
            6562.8 * u.AA
            / self.R_halpha
        )

        obs_scene = (
            scene
            .convolve_constant_fwhm(
                fwhm
            )
        )

        #
        # 2) Construire la grille spectrale
        #
        new_wave = self.spectral_grid(
            obs_scene.wavelength
        )

        #
        # 3) Rebinning conservatif
        #
        obs_scene = (
            obs_scene
            .rebin_flux_conserving(
                new_wave
            )
        )

        #
        # 4) Largeur spectrale de chaque bin
        #
        dlam = np.diff(
            obs_scene.pixel_edges()
        )

        #
        # 5) Flux reçu par pixel spatial
        #
        energy_flux = (
            obs_scene.flux
            *
            self.pixel_area
        )

        #
        # 6) Collecte télescope
        #
        collected_flux = (
            energy_flux
            *
            telescope.collecting_area
            *
            telescope.throughput
            *
            self.throughput
        )

        #
        # 7) Énergie reçue dans chaque bin spectral
        #
        energy_bin = (
            collected_flux
            *
            dlam
            *
            exposure_time
        )

        #
        # 8) Conversion photons/electrons
        #
        photon_energy = (
            h * c
            /
            obs_scene.wavelength
        ).to(u.erg)

        electrons = (
            energy_bin
            /
            photon_energy
        ).decompose()

        return Spectrum(
            wavelength=
                obs_scene.wavelength,
            flux=
                electrons.value
                * u.electron,
            native_fwhm=fwhm,
            meta={
                "instrument":
                    self.name,
                "texp":
                    exposure_time,
                "R":
                    self.R_halpha,
            },
        )