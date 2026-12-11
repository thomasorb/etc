"""
Interferogram : conteneur + traitement pour la branche FTS de l'ETC.

Portage de ORB (orb/fft.py : Interferogram ; orb/sim.py : add_spectrum /
get_interferogram) vers astropy.units, sans dépendance à orb.core.

Conventions (identiques à ORB)
------------------------------
- N échantillons, ZPD à l'indice `zpd_index`, pas OPD `opd_step`
  (déjà multiplié par calib_coeff : opd_step = step * calib_coeff).
- Nyquist : sigma_N = 1 / (2 opd_step). L'ordre d'interférence n place
  la bande dans [n sigma_N, (n+1) sigma_N]. Pour n impair le spectre
  est retourné.
- La FFT est NON normalisée, zero-padding x2, on garde les N premiers
  points : sum(spectre) = (efficacité de modulation) x (électrons reçus).
- Le signal est en électrons PAR PAS (pas par seconde).
"""

from __future__ import annotations

from dataclasses import dataclass, field
import copy

import numpy as np
import scipy.fft

import astropy.units as u

from .spectrum import Spectrum

try:  # fenêtres d'apodisation d'ORB (learner95, gaussienne) si orb est installé
    import orb.utils.fft as _orb_fft
except ImportError:  # pragma: no cover
    _orb_fft = None


from .constants import FWHM_SINC_COEFF, CONTINUOUS_OVERSAMPLING  # noqa: F401  (réexportés)


# ======================================================================
# Cœur numérique (numpy pur, sans unités)
# ======================================================================

def _mertz_ramp(n, zpd_index):
    """Rampe de Mertz (1976), identique à ORB."""
    ramp = np.zeros(n)
    if zpd_index == 0:
        # purement unilatéral : poids 2 sur les OPD > 0 (le côté négatif
        # manquant est symétrique), mais 1 sur le ZPD qui n'est compté
        # qu'une fois. (La rampe ORB donnerait 2 partout : somme du
        # spectre x2 et offset constant dans tous les bins.)
        ramp[:] = 2.0
        ramp[0] = 1.0
    elif zpd_index < n / 2:  # right-sided
        sym_len = zpd_index * 2
        ramp[:sym_len] = np.linspace(0, 2, sym_len)
        ramp[sym_len:] = 2.0
    else:
        sym_len = (n - zpd_index) * 2
        ramp[-sym_len:] = np.linspace(0, 2, sym_len)
        ramp[:-sym_len] = 2.0
    return ramp


def _fft_half_spectrum(data, zpd_index):
    """FFT zero-paddée (x2), N premiers points, phase ZPD corrigée.

    Retourne le spectre complexe sur l'axe replié f_k = k * sigma_N / N.
    """
    n = len(data)
    zp = np.zeros(2 * n)
    zp[:n] = data
    spec = scipy.fft.fft(zp)[:n]
    k = np.arange(n)
    return spec * np.exp(2j * np.pi * k * zpd_index / (2 * n))


def _synthesize(electrons_folded, zpd_index, modulation_efficiency):
    """Spectre replié (électrons par bin, exposition totale) -> interférogramme
    (électrons par pas). Portage de sim.Interferogram.add_spectrum.

        I_j = (1/N) sum_k S_k [1 + m cos(2 pi f_k x_j)]
    """
    s = np.asarray(electrons_folded, dtype=float)
    n = len(s)
    a = np.concatenate((s, np.zeros(n)))
    a_ifft = scipy.fft.ifft(a)
    idx = np.arange(n) - zpd_index
    modulated = 2.0 * a_ifft.real[idx % (2 * n)]  # idx<0 -> OPD négatifs
    return s.sum() / n + modulation_efficiency * modulated


# ======================================================================
# Échantillonnage
# ======================================================================

def fts_sampling(sigma_min, sigma_max, opd_max, zpd_fraction=0.2, order=None,
                 nyquist_margin=1.05):
    """Choisit (ordre, pas OPD, nb de pas, indice ZPD) pour une bande donnée.

    La bande [sigma_min, sigma_max] doit tenir dans un seul ordre. On prend
    l'ordre le plus élevé possible (pas le plus grand = moins de pas) et
    sigma_N au milieu de l'intervalle admissible, pour garder de la marge
    contre le repliement des ailes du filtre.

    order=0 : sigma_N = nyquist_margin * sigma_max (pas de repliement).
    zpd_fraction=0 : interférogramme purement unilatéral (zpd_index = 0).
    """
    smin = u.Quantity(sigma_min).to_value(u.cm**-1)
    smax = u.Quantity(sigma_max).to_value(u.cm**-1)
    if smax <= smin:
        raise ValueError("sigma_max must be > sigma_min")

    n_best = int(np.floor(smin / (smax - smin)))
    if order is None:
        order = n_best
    elif order > n_best:
        raise ValueError(
            f"order {order} impossible: la bande ne tient pas dans un seul "
            f"ordre (max {n_best})"
        )

    hi = smin / order if order > 0 else np.inf  # sigma_N <= smin / n
    lo = smax / (order + 1)  # sigma_N >= smax / (n+1)
    sigma_n = 0.5 * (lo + hi) if np.isfinite(hi) else nyquist_margin * smax

    opd_step = (1.0 / (2.0 * sigma_n)) * u.cm
    opd_max = u.Quantity(opd_max).to(u.cm)

    n_steps = int(np.ceil(
        (opd_max / opd_step).decompose().value / (1.0 - zpd_fraction)
    )) + 1
    zpd_index = int(zpd_fraction * n_steps)
    return order, opd_step, n_steps, zpd_index


# ======================================================================
# Classe Interferogram
# ======================================================================

@dataclass
class Interferogram:
    """
    Parameters
    ----------
    signal : Quantity[electron]
        Électrons par pas, longueur N.
    opd_step : Quantity[length]
        Pas OPD effectif (step * calib_coeff).
    zpd_index : int
    order : int
    variance : Quantity[electron**2] | None
        Variance par pas (Poisson + lecture). Si None : Poisson, = signal.
    """

    signal: u.Quantity
    opd_step: u.Quantity
    zpd_index: int
    order: int
    variance: u.Quantity | None = None
    meta: dict = field(default_factory=dict)

    def __post_init__(self):
        self.signal = u.Quantity(self.signal, u.electron)
        self.opd_step = u.Quantity(self.opd_step).to(u.cm)
        if self.signal.ndim != 1 or len(self.signal) < 2:
            raise ValueError("signal must be 1D with at least 2 samples")
        if not 0 <= self.zpd_index < len(self.signal):
            raise ValueError("zpd must be in the interferogram")
        if self.variance is not None:
            self.variance = u.Quantity(self.variance, u.electron**2)
            if self.variance.shape != self.signal.shape:
                raise ValueError("variance must have the same shape as signal")

    # ------------------------------------------------------------------
    # Propriétés
    # ------------------------------------------------------------------

    @property
    def size(self):
        return len(self.signal)

    def __len__(self):
        return self.size

    @property
    def opd(self):
        return ((np.arange(self.size) - self.zpd_index)
                * self.opd_step.value) * u.cm

    @property
    def opd_max(self):
        """Plus grand OPD (côté long)."""
        return max(self.zpd_index, self.size - 1 - self.zpd_index) * self.opd_step

    @property
    def nyquist(self):
        return (1.0 / (2.0 * self.opd_step)).to(u.cm**-1)

    @property
    def folded_axis(self):
        """Axe replié f_k = k sigma_N / N, croissant."""
        return np.arange(self.size) * (self.nyquist / self.size)

    @property
    def sigma_axis(self):
        """Axe en nombre d'onde de get_spectrum(), croissant."""
        nyq = self.nyquist
        f = self.folded_axis
        if self.order % 2 == 0:
            return self.order * nyq + f
        return ((self.order + 1) * nyq - f)[::-1]

    @property
    def ils_fwhm(self):
        """FWHM nominal (cm-1) de la raie sinc de l'OPD maximal.

        La rampe de Mertz élargit la raie d'environ 7 % (mesuré : 1.63 bin
        au lieu de 1.51 pour zpd = N/5).
        """
        return (FWHM_SINC_COEFF / (2.0 * self.opd_max)).to(u.cm**-1)

    def is_right_sided(self):
        return self.zpd_index < self.size / 2

    def copy(self):
        return copy.deepcopy(self)

    def _clone(self, signal=None, variance=None, zpd_index=None, meta=None):
        return self.__class__(
            signal=self.signal if signal is None else signal,
            opd_step=self.opd_step,
            zpd_index=self.zpd_index if zpd_index is None else zpd_index,
            order=self.order,
            variance=self.variance if variance is None else variance,
            meta=copy.deepcopy(self.meta if meta is None else meta),
        )

    def _var(self):
        """Variance par pas, en électrons**2 (nombre pur)."""
        if self.variance is not None:
            return self.variance.to_value(u.electron**2)
        return np.clip(self.signal.value, 0.0, None)

    # ------------------------------------------------------------------
    # Construction depuis un spectre (ex sim.Interferogram.add_spectrum)
    # ------------------------------------------------------------------

    @classmethod
    def from_spectrum(
        cls,
        spectrum,
        opd_step,
        n_steps,
        zpd_index,
        order,
        modulation_efficiency=1.0,
        meta=None,
        scan_mode="step_scan",
        oversampling=None,
        grid_oversample=1,
    ):
        """Interférogramme attendu (sans bruit) d'un spectre.

        Parameters
        ----------
        spectrum : Spectrum
            Axe en nombre d'onde (croissant), flux = DENSITÉ en
            électrons / cm-1 pour toute l'exposition (donc unités
            electron * cm). Lu hors bande -> 0.
        opd_step : Quantity[length]
            Pas OPD effectif. Avec `oversampling` = k > 1 : pas de NYQUIST,
            le pas réel vaut opd_step / k.
        n_steps, zpd_index : int
            Nombre réel d'échantillons et indice réel du ZPD.
        modulation_efficiency : float ou callable(sigma_cm1) -> array
            Ne module que la partie interférométrique, pas le niveau DC.
        scan_mode : 'step_scan' (défaut, comportement d'origine) ou
            'continuous' (balayage continu : chaque échantillon est la
            moyenne de l'interférogramme sur [x - Δ/2, x + Δ/2], Δ = pas
            réel ; la modulation est multipliée par sinc(σ Δ)). Le mode
            continu exige l'ordre 0.
        oversampling : None ou k
            Suréchantillonnage du pas de Nyquist (pas réel = opd_step / k).
            step_scan : None ou 1 seulement. continuous : None -> 2
            (constants.CONTINUOUS_OVERSAMPLING).
        grid_oversample : int
            Synthèse sur une grille spectrale grid_oversample fois plus fine
            que les bins de la FFT (raie hors centre de bin = vrai sinc).
            1 = comportement d'origine.
        """
        if scan_mode not in ("step_scan", "continuous"):
            raise ValueError("scan_mode : 'step_scan' ou 'continuous'")
        if scan_mode == "step_scan":
            if oversampling not in (None, 1):
                raise ValueError("step_scan : oversampling doit valoir None ou 1")
            k = 1
        else:
            if order != 0:
                raise ValueError("balayage continu : seul l'ordre 0 est possible")
            k = CONTINUOUS_OVERSAMPLING if oversampling is None else oversampling
            if k < 1:
                raise ValueError("oversampling doit être >= 1")
        opd_step = (u.Quantity(opd_step).to(u.cm) / k).to(u.cm)
        nyq = (1.0 / (2.0 * opd_step)).to(u.cm**-1)
        meta = dict(meta or {})
        meta.update(scan_mode=scan_mode, oversampling=k)

        me = modulation_efficiency
        simple = (scan_mode == "step_scan" and grid_oversample == 1 and not callable(me))
        if simple:  # chemin d'origine, inchangé
            df = nyq / n_steps
            f = np.arange(n_steps) * df
            if order % 2 == 0:
                sigma = order * nyq + f
            else:
                sigma = ((order + 1) * nyq - f)[::-1]  # croissant
            dens = spectrum.rebin_to_grid(sigma).flux.to_value(u.electron * u.cm)
            electrons = np.clip(dens, 0.0, None) * df.value  # électrons par bin
            if order % 2 == 1:
                electrons = electrons[::-1]  # retour à l'axe replié croissant
            signal = _synthesize(electrons, zpd_index, me)
        else:
            os_ = int(grid_oversample)
            M = n_steps * os_
            df = nyq.value / M
            f = np.arange(M) * df
            if order % 2 == 0:
                sigma = order * nyq.value + f
            else:
                sigma = ((order + 1) * nyq.value - f)[::-1]
            dens = spectrum.rebin_to_grid(sigma * u.cm**-1).flux.to_value(u.electron * u.cm)
            e = np.clip(dens, 0.0, None) * df
            m = np.asarray(me(sigma) if callable(me) else me, dtype=float)
            m = np.broadcast_to(m, sigma.shape).astype(float)
            if scan_mode == "continuous":
                m = m * np.sinc(sigma * opd_step.value)
            if order % 2 == 1:
                e, m = e[::-1], m[::-1]
            a = scipy.fft.ifft(np.concatenate((e * m, np.zeros(M))))
            idx = (np.arange(n_steps) - zpd_index) % (2 * M)
            signal = e.sum() / n_steps + os_ * 2.0 * a.real[idx]
        return cls(
            signal=signal * u.electron,
            opd_step=opd_step,
            zpd_index=zpd_index,
            order=order,
            meta=meta,
        )

    # ------------------------------------------------------------------
    # Bruit
    # ------------------------------------------------------------------

    def with_noise_model(self, detector, exposure_per_step, n_pixels=1.0):
        """Même signal, avec la variance analytique du détecteur
        (bruit de photons, dark, bias/lecture, gain EM) à chaque pas.

        exposure_per_step : durée de pose d'un pas (T_total / N).
        """
        var = detector.variance(self.signal, exposure_per_step, n_pixels=n_pixels)
        return self._clone(variance=var * u.electron**2)

    def add_noise(self, detector, exposure_per_step, rng=None, n_pixels=1.0):
        """Réalisation bruitée (Poisson, gain EM stochastique, lecture).

        Le signal est référé à l'entrée (divisé par le gain) et le dark
        moyen est soustrait ; la variance analytique est conservée.
        """
        noisy = detector.sample(
            self.signal, exposure_per_step, rng, n_pixels=n_pixels
        )
        out = self.with_noise_model(detector, exposure_per_step, n_pixels)
        return out._clone(signal=noisy * u.electron)

    # ------------------------------------------------------------------
    # Traitements (ORB)
    # ------------------------------------------------------------------

    def subtract_mean(self):
        return self._clone(signal=self.signal - np.nanmean(self.signal))

    def subtract_low_order_poly(self, order=3):
        x = np.arange(self.size)
        ok = ~np.isnan(self.signal.value)
        coeffs = np.polyfit(x[ok], self.signal.value[ok], order)
        return self._clone(signal=(self.signal.value - np.polyval(coeffs, x))
                           * u.electron)

    def apodize(self, window_type):
        """window_type : None | 'learner95' | float | callable(x) -> window.

        'learner95' et les float (gaussienne) sont délégués à orb.utils.fft
        (non réécrits ici pour rester identiques à votre version testée).
        """
        if window_type is None or window_type == "1.0":
            return self.copy()

        x = np.arange(self.size, dtype=float) - self.zpd_index
        x /= max(abs(x[0]), abs(x[-1]))

        if callable(window_type):
            window = window_type(x)
        else:
            if _orb_fft is None:
                raise ImportError(
                    "apodisation 'learner95' / gaussienne : orb.utils.fft "
                    "requis (ou passez une fonction x -> fenêtre)"
                )
            if window_type == "learner95":
                window = _orb_fft.learner95_window(x)
            else:
                window = _orb_fft.gaussian_window(window_type, x)

        var = None if self.variance is None else self.variance * window**2
        return self._clone(signal=self.signal * window, variance=var)

    def symmetric(self):
        """Partie symétrique autour du ZPD."""
        if self.zpd_index == 0:
            raise ValueError("interférogramme unilatéral : pas de partie symétrique")
        if self.is_right_sided():
            lo, hi = 0, self.zpd_index * 2 - 1
        else:
            short = self.size - self.zpd_index
            lo, hi = max(self.zpd_index - short, 0), self.size
        sl = slice(lo, hi)
        var = None if self.variance is None else self.variance[sl]
        return self._clone(signal=self.signal[sl], variance=var,
                           zpd_index=self.zpd_index - lo)

    def multiply_by_mertz_ramp(self):
        ramp = _mertz_ramp(self.size, self.zpd_index)
        var = None if self.variance is None else self.variance * ramp**2
        return self._clone(signal=self.signal * ramp, variance=var)

    # ------------------------------------------------------------------
    # Transformation
    # ------------------------------------------------------------------

    def transform(self):
        """FFT zero-paddée + correction de phase du ZPD.

        Retourne (axe sigma croissant, spectre complexe). Pas de correction
        de phase au-delà du décalage ZPD (OK pour un instrument idéal).
        """
        spec = _fft_half_spectrum(self.signal.value, self.zpd_index)
        sigma = self.sigma_axis
        if self.order % 2 == 1:
            spec = spec[::-1]
        return sigma, spec

    def get_spectrum(self, mertz=True):
        """Méthode classique d'ORB : -mean, rampe de Mertz, FFT.

        Returns
        -------
        Spectrum
            wavelength = nombre d'onde (cm-1), flux = électrons PAR BIN
            (partie réelle), native_fwhm = ILS sinc en cm-1.
            meta['noise_rms'] : bruit rms par bin (électrons), blanc.
        """
        # fige la variance de Poisson AVANT de soustraire la moyenne / rampe
        base = self._clone(variance=self._var() * u.electron**2)
        work = base.subtract_mean()
        if mertz:
            work = work.multiply_by_mertz_ramp()

        sigma, spec = work.transform()

        # bruit blanc : la partie réelle d'une somme de bruit à phases
        # variées garde la moitié de la variance
        noise = np.sqrt(0.5 * np.sum(work._var()))

        meta = dict(self.meta)
        meta.update({"noise_rms": noise * u.electron, "order": self.order})
        return Spectrum(
            wavelength=sigma,
            flux=spec.real * u.electron,
            native_fwhm=self.ils_fwhm,
            meta=meta,
        )

    def convert_to_orb(self, **params):
        """orb.fft.RealInterferogram (paramètres d'observation déduits, params les complètent)."""
        from .orb_bridge import interferogram_to_orb
        return interferogram_to_orb(self, params)

    def plot(self, ax=None, **kwargs):
        import matplotlib.pyplot as plt

        if ax is None:
            _, ax = plt.subplots()
        ax.plot(self.opd.to_value(u.cm), self.signal.value, **kwargs)
        ax.set_xlabel("OPD [cm]")
        ax.set_ylabel("Signal [electron / step]")
        return ax
