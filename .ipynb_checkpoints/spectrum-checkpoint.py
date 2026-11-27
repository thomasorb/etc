from __future__ import annotations

from dataclasses import dataclass, field
import copy

import numpy as np

import astropy.units as u
from astropy.constants import h, c

from scipy.interpolate import interp1d
from scipy.signal import fftconvolve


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

        dl = np.gradient(
            self.wavelength
        )

        return np.sum(
            self.flux * dl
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
            .to(
                self.wavelength.unit
            )
        )

        wmax = (
            u.Quantity(wmax)
            .to(
                self.wavelength.unit
            )
        )

        mask = (
            (self.wavelength >= wmin)
            &
            (self.wavelength <= wmax)
        )

        return self._clone(
            wavelength=self.wavelength[mask],
            flux=self.flux[mask],
        )

    # ------------------------------------------------------------------
    # Rebinning
    # ------------------------------------------------------------------

    def rebin_flux_conserving(
        self,
        new_wavelength,
    ):

        new_wavelength = (
            u.Quantity(
                new_wavelength
            )
            .to(
                self.wavelength.unit
            )
        )

        old_edges = self.pixel_edges()

        old_widths = np.diff(
            old_edges
        )

        pixel_flux = (
            self.flux
            * old_widths
        )

        cumulative = np.concatenate(
            (
                [0.0],
                np.cumsum(
                    pixel_flux.value
                ),
            )
        )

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

        new_edges = (
            self.pixel_edges_from_grid(
                new_wavelength
            )
        )

        cumulative_new = cdf(
            new_edges.value
        )

        pixel_flux_new = np.diff(
            cumulative_new
        )

        widths_new = np.diff(
            new_edges
        )

        flux_new = (
            pixel_flux_new
            * pixel_flux.unit
            / widths_new
        )

        return self._clone(
            wavelength=new_wavelength,
            flux=flux_new,
            native_fwhm=None,
        )

    def sample(
        self,
        wavelength,
    ):

        return self.rebin_flux_conserving(
            wavelength
        )

    # ------------------------------------------------------------------
    # Log grid
    # ------------------------------------------------------------------

    def to_log_grid(
        self,
        npix,
    ):

        unit = (
            self.wavelength.unit
        )

        grid = np.exp(
            np.linspace(
                np.log(
                    self.wmin.to_value(
                        unit
                    )
                ),
                np.log(
                    self.wmax.to_value(
                        unit
                    )
                ),
                npix,
            )
        )

        return self.rebin_flux_conserving(
            grid * unit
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
            other.rebin_flux_conserving(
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
            other.rebin_flux_conserving(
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