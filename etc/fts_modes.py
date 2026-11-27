"""
Modes d'observation FTS (branche etc-verif) : nouvelle classe et outils.

Ne modifie pas `Interferometer` : `ScanningInterferometer` en hérite et
ajoute des options, toutes neutres par défaut sauf `cameras` (2, voir B6).

    oversample      A2/B : synthèse de l'interférogramme sur une grille
                    spectrale suréchantillonnée (raie hors centre de bin =
                    vrai sinc, Σp²/L² = 1). 1 = comportement d'origine.
    step, order     B3 : pas OPD imposé (ex. SITELLE SN3 : 2943 nm, ordre 8).
    cameras         B6 : 2 = deux sorties lues (tout le flux, lecture et
                    fond des deux caméras) ; 1 = une sortie (moitié du flux).
    frame_policy    A6/A7/B4 : 'detector' (cadence du détecteur, d'origine),
                    'per_step' (une image par pas ou par échantillon),
                    'optimal' (cadence minimale : >= 1 image par échantillon
                    et <= pc_lambda_max e-/pixel/image en comptage de photons).
    me_curve        B7 : efficacité de modulation en fonction de lambda
                    (callable(lambda Quantity) -> array, ou (lambda_nm, EM)).
    binning_mode    A7 : 'software' (d'origine : lecture et CIC de chaque
                    pixel) ou 'chip' (binning sur la puce avant
                    amplification : une lecture et un CIC par superpixel).
    overhead_per_step, overhead_per_cube : B3/B10, frais (n'affectent pas le
                    SNR ; voir cube_overheads()).
"""

from __future__ import annotations

import dataclasses
from dataclasses import dataclass, field
import warnings

import numpy as np
import scipy.fft
import astropy.units as u

from .interferometer import Interferometer
from .interferogram import Interferogram, FWHM_SINC_COEFF
from .detector import Detector, _variance
from .common import LAMBDA_HALPHA


# ======================================================================
# Résolution (A4 / B2)
# ======================================================================

def r_halpha_for(R, lam_ref):
    """R(Hα) tel que R(lam_ref) = R, à Δσ constant : R(λ) = R(Hα) λ_Hα / λ.
    (R = λ / FWHM du sinc, convention de l'ETC et de l'ETC du CFHT.)"""
    lam_ref = u.Quantity(lam_ref, u.AA)
    return float(R * (lam_ref / LAMBDA_HALPHA).decompose())


def resolution_table(instrument, lines):
    """{nom: R = λ / FWHM(λ)} pour un instrument (fwhm_at) et des raies
    {nom: lambda}."""
    out = {}
    for name, lam in lines.items():
        lam = u.Quantity(lam, u.AA)
        out[name] = float((lam / instrument.fwhm_at(lam)).decompose())
    return out


# ======================================================================
# Détecteur binné sur la puce (A7)
# ======================================================================

@dataclass(frozen=True)
class ChipBinnedDetector(Detector):
    """Binning sur la puce, avant le registre d'amplification :
    une lecture et un CIC par superpixel ; l'obscurité de tous les pixels
    s'additionne. Dans variance(), n_pixels = nombre de SUPERpixels lus.
    Le comptage de photons se fait sur le superpixel (coïncidences sur
    n_superpixels x n_images)."""

    pixels_per_superpixel: int = 1

    def background_electrons(self, exposure, n_pixels=1.0):
        t = u.Quantity(exposure).to_value(u.s)
        return n_pixels * (self.pixels_per_superpixel * self.dark_current.value * t
                           + self.n_frames(exposure) * self.cic)

    @classmethod
    def from_detector(cls, det, pixels_per_superpixel):
        kw = {f.name: getattr(det, f.name) for f in dataclasses.fields(Detector)}
        return cls(pixels_per_superpixel=int(pixels_per_superpixel), **kw)


# ======================================================================
# Cadence (B4)
# ======================================================================

def optimal_frame_time(rate_per_pixel, t_sample, photon_counting,
                       lam_max=0.1, fps_max=16.7):
    """Durée d'image la plus longue qui respecte :
      - au moins une image par échantillon (<= t_sample) ;
      - en comptage de photons, <= lam_max e-/pixel/image ;
      - au plus fps_max images/s.
    Retourne (frame_time_s, ok) ; ok = False si le comptage de photons
    exige une cadence > fps_max (on prend alors 1/fps_max)."""
    ft = float(t_sample)
    if photon_counting and rate_per_pixel > 0:
        ft = min(ft, lam_max / rate_per_pixel)
    ok = ft >= 1.0 / fps_max * (1 - 1e-12)
    return max(ft, 1.0 / fps_max), ok


# ======================================================================
# Interféromètre à balayage
# ======================================================================

@dataclass
class ScanningInterferometer(Interferometer):

    step: u.Quantity | None = None
    oversample: int = 1
    cameras: int = 2
    frame_policy: str = "detector"
    pc_lambda_max: float = 0.1
    fps_max: float = 16.7
    me_curve: object = None
    binning_mode: str = "software"
    overhead_per_step: u.Quantity = field(default_factory=lambda: 0.0 * u.s)
    overhead_per_cube: u.Quantity = field(default_factory=lambda: 0.0 * u.s)

    def __post_init__(self):
        super().__post_init__()
        if self.cameras not in (1, 2):
            raise ValueError("cameras doit valoir 1 ou 2")
        if self.frame_policy not in ("detector", "per_step", "optimal"):
            raise ValueError("frame_policy : 'detector', 'per_step' ou 'optimal'")
        if self.binning_mode not in ("software", "chip"):
            raise ValueError("binning_mode : 'software' ou 'chip'")
        if self.step is not None:
            self.step = u.Quantity(self.step).to(u.nm)
            if self.order is None:
                raise ValueError("un pas imposé exige un ordre")
        self.oversample = int(self.oversample)
        self.overhead_per_step = u.Quantity(self.overhead_per_step, u.s)
        self.overhead_per_cube = u.Quantity(self.overhead_per_cube, u.s)
        self._last_frames = None

    # ------------------------------------------------------------------
    @property
    def sampling(self):
        if self.step is None:
            return super().sampling
        opd_step = self.step.to(u.cm)
        nyq = 1 / (2 * opd_step.value)
        lo, hi = (1 / b.to_value(u.cm) for b in self.bandwidth[::-1])
        if not (self.order * nyq <= lo * (1 + 1e-6) and hi <= (self.order + 1) * nyq * (1 + 1e-6)):
            warnings.warn(f"bande hors de l'ordre {self.order} avec le pas {self.step} :"
                          " repliement des bords", stacklevel=2)
        n = int(np.ceil((self.opd_max / opd_step).decompose().value
                        / (1.0 - self.zpd_fraction))) + 1
        return self.order, opd_step, n, int(self.zpd_fraction * n)

    def cube_overheads(self):
        return (self.n_steps * self.overhead_per_step + self.overhead_per_cube).to(u.s)

    # ------------------------------------------------------------------
    def detected_spectrum(self, scene, telescope, exposure_time):
        spec = super().detected_spectrum(scene, telescope, exposure_time)
        if self.cameras == 1:
            spec = spec._clone(flux=spec.flux * 0.5)
        return spec

    def _me_on(self, sigma_cm1):
        if self.me_curve is None:
            return self.modulation_efficiency
        lam = (1 / np.where(sigma_cm1 > 0, sigma_cm1, np.inf)) * u.cm
        if callable(self.me_curve):
            return np.asarray(self.me_curve(lam), float)
        x, y = self.me_curve
        return np.interp(lam.to_value(u.nm), x, y)

    def make_interferogram(self, scene, telescope, exposure_time):
        if self.oversample == 1 and self.me_curve is None:
            return super().make_interferogram(scene, telescope, exposure_time)
        spec = self.detected_spectrum(scene, telescope, exposure_time)
        dens_spec = self._to_sigma_density(spec)
        order, opd_step, n, zpd = self.sampling
        nyq = (1.0 / (2.0 * opd_step)).to_value(u.cm**-1)
        os_ = self.oversample
        M = n * os_
        df = nyq / n / os_
        f = np.arange(M) * df
        if order % 2 == 0:
            sigma = order * nyq + f
        else:
            sigma = ((order + 1) * nyq - f)[::-1]
        dens = dens_spec.rebin_to_grid(sigma * u.cm**-1).flux.to_value(u.electron * u.cm)
        e = np.clip(dens, 0.0, None) * df
        m = np.broadcast_to(self._me_on(sigma), sigma.shape).astype(float)
        if order % 2 == 1:
            e, m = e[::-1], m[::-1]
        a = np.concatenate((e * m, np.zeros(M)))
        A = scipy.fft.ifft(a)
        idx = (np.arange(n) - zpd) % (2 * M)
        sig = e.sum() / n + os_ * 2.0 * A.real[idx]
        return Interferogram(signal=sig * u.electron, opd_step=opd_step,
                             zpd_index=zpd, order=order,
                             meta={"instrument": self.name,
                                   "texp": u.Quantity(exposure_time).to(u.s)})

    # ------------------------------------------------------------------
    def _frame_detector(self, interf, t_step):
        """Détecteur avec la cadence choisie, et infos de cadence."""
        det = self.detector
        nb2 = self.binning**2
        ts = u.Quantity(t_step).to_value(u.s)
        rate = float(np.mean(np.clip(interf.signal.value, 0, None))) / ts / self.cameras / nb2
        info = {"t_step_s": ts, "rate_e_per_pix_s": rate, "pc_ok": True}
        if self.frame_policy == "per_step":
            det = dataclasses.replace(det, frame_time=ts * (1 + 1e-9) * u.s)
        elif self.frame_policy == "optimal":
            per_pix = rate * (nb2 if self.binning_mode == "chip" else 1)
            ft, ok = optimal_frame_time(per_pix, ts, det.photon_counting,
                                        self.pc_lambda_max, self.fps_max)
            info["pc_ok"] = ok
            nf = int(np.ceil(ts / ft - 1e-9))
            det = dataclasses.replace(det, frame_time=(ts / nf) * (1 + 1e-9) * u.s)
        if self.binning_mode == "chip":
            det = ChipBinnedDetector.from_detector(det, nb2)
        nf = det.n_frames(ts * u.s)
        info.update(frames_per_step=nf, n_images=nf * self.n_steps,
                    frame_time_s=ts / nf, cadence_hz=nf / ts)
        return det, info

    def observe(self, scene, telescope, exposure_time, noise=False, rng=None):
        exposure_time = u.Quantity(exposure_time).to(u.s)
        interf = self.make_interferogram(scene, telescope, exposure_time)
        t_step = self.exposure_per_step(exposure_time)
        det, info = self._frame_detector(interf, t_step)
        n_pix = self.cameras * (1 if self.binning_mode == "chip" else self.binning**2)
        if noise:
            interf = interf._clone(signal=det.sample(interf.signal, t_step, rng,
                                                     n_pixels=n_pix) * u.electron)
            interf = interf._clone(variance=det.variance(
                interf.signal, t_step, n_pixels=n_pix) * u.electron**2)
        else:
            interf = interf.with_noise_model(det, t_step, n_pixels=n_pix)
        out = self.reconstruct(interf)
        out.meta["frames"] = info
        self._last_frames = info
        return out
