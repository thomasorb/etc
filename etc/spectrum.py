from __future__ import annotations

from dataclasses import dataclass, field
import copy

import numpy as np

import astropy.units as u
from astropy.constants import h, c

from scipy.interpolate import interp1d
from scipy.signal import fftconvolve

import matplotlib.pyplot as plt


@dataclass(slots=True)
class Spectrum:
    """
    Generic 1D spectrum.

    Parameters
    ----------
    wavelength : Quantity
        Spectral coordinate (wavelength or wavenumber)

    flux : Quantity
        Spectral density

    native_fwhm : Quantity | None
        Native instrumental FWHM

    meta : dict
        Arbitrary metadata
    """

    wavelength: u.Quantity
    flux: u.Quantity

    native_fwhm: u.Quantity | None = None

    meta: dict = field(default_factory=dict)

    # ------------------------------------------------------------------
    # Constructor checks
    # ------------------------------------------------------------------

    def __post_init__(self):

        self.wavelength = u.Quantity(
            self.wavelength,
            copy=False,
        )

        self.flux = u.Quantity(
            self.flux,
            copy=False,
        )

        if self.wavelength.ndim != 1:
            raise ValueError(
                "wavelength must be 1D"
            )

        if self.flux.ndim != 1:
            raise ValueError(
                "flux must be 1D"
            )

        if len(self.wavelength) != len(
            self.flux
        ):
            raise ValueError(
                "wavelength and flux lengths differ"
            )

        if np.any(
            np.diff(
                self.wavelength.value
            ) <= 0
        ):
            raise ValueError(
                "wavelength axis must be strictly increasing"
            )

    # ------------------------------------------------------------------
    # Properties
    # ------------------------------------------------------------------

    @property
    def size(self):

        return len(self.wavelength)

    @property
    def wmin(self):

        return self.wavelength[0]

    @property
    def wmax(self):

        return self.wavelength[-1]

    @property
    def mean_wavelength(self):

        return np.mean(
            self.wavelength
        )

    @property
    def spectral_step(self):
        return np.median(
            np.diff(self.wavelength)
        )
        
    @property
    def spectral_sampling(self):
        return self.wavelength / self.spectral_step

    @property
    def is_photon_flux(self):
        """
        True if the flux unit contains photons.
        """
    
        return (
            u.photon
            in self.flux.unit.bases
        )

    @property
    def flambda(self):
    
        return self.to_flambda()
    
    
    @property
    def nlambda(self):
    
        return self.to_nlambda()

    # ------------------------------------------------------------------
    # Copy
    # ------------------------------------------------------------------

    def copy(self):

        return copy.deepcopy(self)

    def _clone(
        self,
        *,
        wavelength=None,
        flux=None,
        native_fwhm=None,
        meta=None,
    ):

        return self.__class__(
            wavelength=self.wavelength
            if wavelength is None
            else wavelength,

            flux=self.flux
            if flux is None
            else flux,

            native_fwhm=self.native_fwhm
            if native_fwhm is None
            else native_fwhm,

            meta=(
                copy.deepcopy(
                    self.meta
                )
                if meta is None
                else copy.deepcopy(meta)
            ),
        )

    # ------------------------------------------------------------------
    # Pixel geometry
    # ------------------------------------------------------------------

    @staticmethod
    def pixel_edges_from_grid(
        wavelength,
    ):

        wavelength = u.Quantity(
            wavelength
        )

        x = wavelength.value

        edges = np.empty(
            len(x) + 1
        )

        edges[1:-1] = (
            x[:-1] + x[1:]
        ) / 2.0

        edges[0] = (
            x[0]
            - (edges[1] - x[0])
        )

        edges[-1] = (
            x[-1]
            + (x[-1] - edges[-2])
        )

        return edges * wavelength.unit

    def pixel_edges(self):

        return self.pixel_edges_from_grid(
            self.wavelength
        )

    # ------------------------------------------------------------------
    # Integration
    # ------------------------------------------------------------------

    def integrate(self):
    
        widths = np.diff(
            self.pixel_edges()
        )
    
        return np.sum(
            self.flux * widths
        )


    
    # ------------------------------------------------------------------
    # Crop
    # ------------------------------------------------------------------

    def crop(
        self,
        wmin,
        wmax,
    ):
    
        wmin = (
            u.Quantity(wmin)
            .to(self.wavelength.unit)
        )
    
        wmax = (
            u.Quantity(wmax)
            .to(self.wavelength.unit)
        )

        edges = self.pixel_edges()
    
        new_edges = np.concatenate(
            (
                [wmin.value],
                edges[
                    (
                        edges > wmin
                    )
                    &
                    (
                        edges < wmax
                    )
                ].value,
                [wmax.value],
            )
        ) * self.wavelength.unit
    
        centres = (
            new_edges[:-1]
            + new_edges[1:]
        ) / 2
    
        return (
            self.rebin_flux_conserving(
                centres
            )
        )

    # ------------------------------------------------------------------
    # Rebinning
    # ------------------------------------------------------------------

    def rebin_flux_conserving(
        self,
        new_wavelength,
    ):

        """for uniform grid"""

        old_edges = self.pixel_edges()

        new_edges = np.linspace(
            old_edges[0].value,
            old_edges[-1].value,
            len(new_wavelength) + 1,
        ) * old_edges.unit

        #new_edges = self.pixel_edges_from_grid(
        #    new_wavelength
        #)
        
        old_left = old_edges[:-1].value
        old_right = old_edges[1:].value
    
        new_left = new_edges[:-1].value
        new_right = new_edges[1:].value
    
        old_flux = self.flux.value
    
        out = np.zeros(
            len(new_wavelength)
        )
    
        i = 0
    
        for j, (L, R) in enumerate(
            zip(new_left, new_right)
        ):
    
            while (
                i < len(old_flux)
                and old_right[i] <= L
            ):
                i += 1
    
            k = i
    
            total = 0.0
    
            while (
                k < len(old_flux)
                and old_left[k] < R
            ):
    
                overlap = (
                    min(
                        R,
                        old_right[k]
                    )
                    -
                    max(
                        L,
                        old_left[k]
                    )
                )
    
                if overlap > 0:
    
                    total += (
                        overlap
                        *
                        old_flux[k]
                    )
    
                k += 1
    
            out[j] = total / (R - L)

        centers = (
            new_edges[:-1]
            + new_edges[1:]
        ) / 2

        return self._clone(
            wavelength=centers,
            flux=out * self.flux.unit,
            native_fwhm=self.native_fwhm,
            meta=dict(self.meta),
        )

    def rebin_to_grid(
        self,
        new_wavelength,
    ):
        """
        Rebin spectrum onto an arbitrary grid while
        conserving the integrated flux.
    
        Parameters
        ----------
        new_wavelength : Quantity
            New spectral grid (bin centres).
    
        Returns
        -------
        Spectrum
        """
    
        new_wavelength = (
            u.Quantity(new_wavelength)
            .to(self.wavelength.unit)
        )
    
        if len(new_wavelength) < 2:
            raise ValueError(
                "New grid must contain at least 2 points."
            )
    
        # --------------------------------------------------
        # Original pixel geometry
        # --------------------------------------------------
    
        old_edges = self.pixel_edges()
    
        old_widths = np.diff(
            old_edges
        )
    
        # Flux integrated per pixel
        pixel_flux = (
            self.flux
            * old_widths
        )
    
        # --------------------------------------------------
        # Cumulative flux
        # --------------------------------------------------
    
        cumulative = np.concatenate(
            (
                [0.0],
                np.cumsum(
                    pixel_flux.to_value(
                        pixel_flux.unit
                    )
                ),
            )
        )
    
        # --------------------------------------------------
        # Interpolate cumulative flux
        # --------------------------------------------------
    
        cdf = interp1d(
            old_edges.value,
            cumulative,
            kind="linear",
            bounds_error=False,
            fill_value=(
                0.0,
                cumulative[-1],
            ),
        )
    
        # --------------------------------------------------
        # New pixel geometry
        # --------------------------------------------------
    
        new_edges = (
            self.pixel_edges_from_grid(
                new_wavelength
            )
            .to(
                old_edges.unit
            )
        )
    
        # --------------------------------------------------
        # Flux in new pixels
        # --------------------------------------------------
    
        cumulative_new = cdf(
            new_edges.value
        )
    
        new_pixel_flux = np.diff(
            cumulative_new
        )
    
        new_widths = np.diff(
            new_edges
        )
    
        # Flux density
        new_flux = (
            new_pixel_flux
            * pixel_flux.unit
            / new_widths
        )
    
        return self._clone(
            wavelength=new_wavelength,
            flux=new_flux,
            native_fwhm=None,
        )
    
    def sample(
        self,
        wavelength,
    ):

        return self.rebin_to_grid(
            wavelength
        )

    # ------------------------------------------------------------------
    # Log grid
    # ------------------------------------------------------------------

    def to_log_grid(
        self,
        npix,
    ):

        unit = self.wavelength.unit
    
        log_grid = np.exp(
            np.linspace(
                np.log(
                    self.wmin.to_value(unit)
                ),
                np.log(
                    self.wmax.to_value(unit)
                ),
                npix,
            )
        ) * unit
    
        return self.rebin_to_grid(
            log_grid
        )

    # ------------------------------------------------------------------
    # Energy -> photons
    # ------------------------------------------------------------------

    def to_photons(self):

        photon_energy = (
            h * c
            / self.wavelength
        )

        photon_flux = (
            self.flux
            / photon_energy
        )

        return self._clone(
            flux=photon_flux
        )

    # ------------------------------------------------------------------
    # λ -> σ
    # ------------------------------------------------------------------

    def to_wavenumber(
        self,
        sigma_unit=u.cm**-1,
    ):

        lam = self.wavelength.to(
            u.cm
        )

        sigma = (
            1.0 / lam
        ).to(
            sigma_unit
        )

        flux_sigma = (
            self.flux
            * lam**2
        )

        order = np.argsort(
            sigma.value
        )

        return self._clone(
            wavelength=sigma[order],
            flux=flux_sigma[order],
            native_fwhm=None,
        )

    # ------------------------------------------------------------------
    # σ -> λ
    # ------------------------------------------------------------------

    def to_wavelength(
        self,
        wavelength_unit=u.AA,
    ):

        sigma = self.wavelength.to(
            u.cm**-1
        )

        lam = (
            1.0 / sigma
        ).to(
            wavelength_unit
        )

        flux_lambda = (
            self.flux
            / lam.to(u.cm)**2
        )

        order = np.argsort(
            lam.value
        )

        return self._clone(
            wavelength=lam[order],
            flux=flux_lambda[order],
            native_fwhm=None,
        )

    # ------------------------------------------------------------------
    # Convolution
    # ------------------------------------------------------------------

    def convolve_constant_fwhm(
        self,
        fwhm,
    ):
        """
        Requires approximately uniform wavelength sampling.
        """

        fwhm = (
            u.Quantity(fwhm)
            .to(
                self.wavelength.unit
            )
        )

        step = np.median(
            np.diff(
                self.wavelength.value
            )
        )

        sigma_pix = (
            fwhm.value
            /
            (
                2.354820045
                * step
            )
        )

        if sigma_pix < 0.5:

            return self.copy()

        half_width = int(
            np.ceil(
                6 * sigma_pix
            )
        )

        x = np.arange(
            -half_width,
            half_width + 1
        )

        kernel = np.exp(
            -0.5
            *
            (
                x
                / sigma_pix
            )**2
        )

        kernel /= kernel.sum()

        flux0 = self.integrate()

        padded = np.pad(
            self.flux.value,
            half_width,
            mode="symmetric",
        )

        conv = fftconvolve(
            padded,
            kernel,
            mode="same",
        )

        conv = conv[
            half_width:-half_width
        ]

        out = self._clone(
            flux=conv
            * self.flux.unit
        )

        flux1 = out.integrate()

        out = out * (
            flux0 / flux1
        )

        return out

    # ------------------------------------------------------------------
    # Resolution degradation
    # ------------------------------------------------------------------

    def degrade_to_fwhm(
        self,
        target_fwhm,
    ):

        if self.native_fwhm is None:

            raise ValueError(
                "native_fwhm is not defined"
            )

        target_fwhm = (
            u.Quantity(
                target_fwhm
            )
            .to(
                self.native_fwhm.unit
            )
        )

        native = (
            self.native_fwhm
            .to(
                target_fwhm.unit
            )
        )

        if np.isclose(
            target_fwhm.value,
            native.value,
        ):

            return self.copy()

        if target_fwhm < native:

            raise ValueError(
                "cannot improve resolution"
            )

        kernel_fwhm = np.sqrt(
            target_fwhm**2
            -
            native**2
        )

        out = (
            self
            .convolve_constant_fwhm(
                kernel_fwhm
            )
        )

        out.native_fwhm = (
            target_fwhm
        )

        return out

    # ------------------------------------------------------------------
    # Arithmetic
    # ------------------------------------------------------------------

    def __add__(
        self,
        other,
    ):

        if not isinstance(
            other,
            Spectrum,
        ):
            return NotImplemented

        other = (
            other.rebin_to_grid(
                self.wavelength
            )
        )

        return self._clone(
            flux=self.flux + other.flux,
            native_fwhm=None,
        )

    def __sub__(
        self,
        other,
    ):

        if not isinstance(
            other,
            Spectrum,
        ):
            return NotImplemented

        other = (
            other.rebin_to_grid(
                self.wavelength
            )
        )

        return self._clone(
            flux=self.flux - other.flux,
            native_fwhm=None,
        )

    def __mul__(
        self,
        scalar,
    ):

        return self._clone(
            flux=self.flux * scalar,
        )

    __rmul__ = __mul__

    def __truediv__(
        self,
        scalar,
    ):

        return self._clone(
            flux=self.flux / scalar,
        )

    def __len__(self):

        return self.size


    def convert_flux_unit(
        self,
        unit,
    ):
        return self._clone(
            flux=self.flux.to(unit)
        )
    
    def plot(
        self,
        ax=None,
        *,
        wavelength_unit=u.AA,
        flux_unit=None,
        label=None,
        color=None,
        lw=1.0,
        alpha=1.0,
        logx=False,
        logy=False,
        max_points=20000,
        **kwargs,
    ):
        """
        Plot the spectrum.
    
        By default spectra are displayed as F_lambda
        in erg/s/cm²/Å.
    
        Parameters
        ----------
        ax : matplotlib axis, optional
    
        wavelength_unit : astropy unit
            Spectral unit used on the x-axis.
    
        flux_unit : astropy unit or None
            Flux unit for display.
    
            If None, the spectrum is automatically
            converted to F_lambda.
    
        max_points : int
            Maximum number of displayed samples.
    
        Returns
        -------
        matplotlib.axes.Axes
        """
    
        import matplotlib.pyplot as plt
    
        # --------------------------------------------------
        # Create axis if needed
        # --------------------------------------------------
    
        if ax is None:
    
            _, ax = plt.subplots()
    
        # --------------------------------------------------
        # Default display:
        # energy spectral density
        # --------------------------------------------------
    
        if flux_unit is None:

            spec = self.to_flambda(
                wavelength_unit
            )
        
            wave = spec.wavelength
        
            flux = spec.flux
            
        # --------------------------------------------------
        # Explicit flux unit
        # --------------------------------------------------
    
        else:
    
            wave = self.wavelength.to(
                wavelength_unit
            )
    
            flux = self.flux.to(
                flux_unit
            )
    
        # --------------------------------------------------
        # Decimate very large spectra
        # --------------------------------------------------
    
        if len(wave) > max_points:
    
            step = max(
                1,
                len(wave) // max_points
            )
    
            wave = wave[::step]
            flux = flux[::step]
    
        # --------------------------------------------------
        # Plot
        # --------------------------------------------------
    
        ax.plot(
            wave.value,
            flux.value,
            label=label,
            color=color,
            lw=lw,
            alpha=alpha,
            **kwargs,
        )
    
        # --------------------------------------------------
        # Labels
        # --------------------------------------------------
    
        if wave.unit.is_equivalent(
            u.cm**-1
        ):
    
            xlabel = (
                f"Wavenumber [{wave.unit}]"
            )
    
        else:
    
            xlabel = (
                f"Wavelength [{wave.unit}]"
            )
    
        ylabel = (
            f"Flux [{flux.unit}]"
        )
    
        ax.set_xlabel(
            xlabel
        )
    
        ax.set_ylabel(
            ylabel
        )
    
        # --------------------------------------------------
        # Scales
        # --------------------------------------------------
    
        if logx:
    
            ax.set_xscale(
                "log"
            )
    
        if logy:
    
            ax.set_yscale(
                "log"
            )
    
        # --------------------------------------------------
        # Legend
        # --------------------------------------------------
    
        if label is not None:
    
            ax.legend()
    
        return ax
    
    # ------------------------------------------------------------------
    # Convenience
    # ------------------------------------------------------------------
    
    def quicklook(
        self,
        **kwargs,
    ):
    
        import matplotlib.pyplot as plt
    
        ax = self.plot(
            **kwargs
        )
    
        plt.show()
    
        return ax


  # ------------------------------------------------------------------
    # Convert to F_lambda
    # ------------------------------------------------------------------
    
    def convert_to_orb(self, **params):
        """Objet ORB équivalent (voir etc.orb_bridge) : orb.fft.RealSpectrum fittable pour un
        spectre FTS simulé (Simulation.run()), orb.core.Cm1Vector1d sinon. params : paramètres
        ORB ajoutés ou remplacés."""
        from .orb_bridge import spectrum_to_orb
        return spectrum_to_orb(self, **params)

    def to_flambda(
        self,
        wavelength_unit=u.AA,
    ):
        """
        Convert photon spectral density N_lambda
        into energy spectral density F_lambda.
    
        Any additional units are preserved
        (m^-2, arcsec^-2, sr^-1, etc.).
        """
    
        wave = self.wavelength.to(
            wavelength_unit
        )
    
        # --------------------------------------------------
        # Already energy density
        # --------------------------------------------------
    
        if not self.is_photon_flux:
    
            return self._clone(
                wavelength=wave,
                flux=self.flux.to(
                    self.flux.unit
                    * self.wavelength.unit
                    / wavelength_unit
                ),
            )
    
        # --------------------------------------------------
        # Remove photon from unit
        # --------------------------------------------------
    
        base_unit = (
            self.flux.unit
            / u.photon
        )
    
        energy_per_photon = (
            h * c
            / self.wavelength
        ).to(u.erg)
    
        values = (
            self.flux.value
            * energy_per_photon.value
        )
    
        flux = (
            values
            * base_unit
            * u.erg
        )
    
        flux = flux.to(
            flux.unit
            * self.wavelength.unit
            / wavelength_unit
        )
    
        return self._clone(
            wavelength=wave,
            flux=flux,
        )
    
    
    # ------------------------------------------------------------------
    # Convert to N_lambda
    # ------------------------------------------------------------------
    
    def to_nlambda(
        self,
        wavelength_unit=u.AA,
    ):
        """
        Convert energy spectral density F_lambda
        into photon spectral density N_lambda.
    
        Any additional units are preserved
        (m^-2, arcsec^-2, sr^-1, etc.).
        """
    
        wave = self.wavelength.to(
            wavelength_unit
        )
    
        # --------------------------------------------------
        # Already photon density
        # --------------------------------------------------
    
        if self.is_photon_flux:
    
            return self._clone(
                wavelength=wave,
                flux=self.flux.to(
                    self.flux.unit
                    * self.wavelength.unit
                    / wavelength_unit
                ),
            )
    
        # --------------------------------------------------
        # Remove erg from unit
        # --------------------------------------------------
    
        base_unit = (
            self.flux.unit
            / u.erg
        )
    
        energy_per_photon = (
            h * c
            / self.wavelength
        ).to(u.erg)
    
        values = (
            self.flux.value
            / energy_per_photon.value
        )
    
        flux = (
            values
            * base_unit
            * u.photon
        )
    
        flux = flux.to(
            flux.unit
            * self.wavelength.unit
            / wavelength_unit
        )
    
        return self._clone(
            wavelength=wave,
            flux=flux,
        )