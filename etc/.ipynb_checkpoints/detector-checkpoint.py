"""
Modèle de détecteur commun au spectrographe et au FTS.

Tout est exprimé en électrons *référés à l'entrée* (avant gain EM) : signal
et bruit sont directement comparables entre instruments.

    variance = F² (signal + n_pix * dark) + n_pix * (bias_noise / G)²

- F² = 2 si emccd_gain est donné (gain stochastique, facteur de bruit
  excédentaire), 1 sinon ; G = emccd_gain, ou 1 si None.
- dark : électrons d'obscurité par pixel pendant UNE pose (dark_current * t).
  Il est amplifié par le gain EM comme le signal.
- bias_noise : bruit de lecture / de bias (e- rms par pixel et par lecture),
  appliqué APRÈS le gain, d'où le /G.
- Les niveaux moyens de bias et de dark sont supposés soustraits.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

import astropy.units as u


def _variance(mean_e, dark_e, n_pixels, bias, gain, stochastic):
    f2 = 2.0 if stochastic else 1.0
    mu = np.clip(np.asarray(mean_e, dtype=float), 0.0, None)
    return f2 * (mu + n_pixels * dark_e) + n_pixels * (bias / gain) ** 2


def _sample(mean_e, dark_e, n_pixels, bias, gain, stochastic, rng):
    mu = np.clip(np.asarray(mean_e, dtype=float), 0.0, None)
    dark_tot = n_pixels * dark_e

    n = rng.poisson(mu + dark_tot).astype(float)

    if stochastic:
        # registre à multiplication : sortie ~ Gamma(n, G) pour n électrons
        out = np.zeros_like(n)
        pos = n > 0
        out[pos] = rng.gamma(n[pos], gain)
    else:
        out = n

    out = out + rng.normal(0.0, np.sqrt(n_pixels) * bias, size=n.shape)

    return out / gain - dark_tot  # référé à l'entrée, dark moyen soustrait


@dataclass(frozen=True)
class Detector:
    """
    Parameters
    ----------
    bias_noise : Quantity[electron]
        Bruit de lecture / bias, e- rms par pixel et par lecture.
    dark_current : Quantity[electron / s]
        Courant d'obscurité par pixel.
    emccd_gain : float | None
        None : CCD classique (gain 1, non stochastique).
        Sinon : gain EM (>= 1) stochastique.
    """

    bias_noise: u.Quantity = field(default_factory=lambda: 0.0 * u.electron)
    dark_current: u.Quantity = field(
        default_factory=lambda: 0.0 * u.electron / u.s
    )
    emccd_gain: float | None = None

    def __post_init__(self):
        object.__setattr__(
            self, "bias_noise", u.Quantity(self.bias_noise, u.electron)
        )
        object.__setattr__(
            self,
            "dark_current",
            u.Quantity(self.dark_current, u.electron / u.s),
        )
        if self.emccd_gain is not None and self.emccd_gain < 1:
            raise ValueError("emccd_gain must be >= 1 (or None)")

    @property
    def gain(self):
        return 1.0 if self.emccd_gain is None else float(self.emccd_gain)

    @property
    def stochastic(self):
        return self.emccd_gain is not None

    def dark_electrons(self, exposure):
        """Électrons d'obscurité par pixel pendant `exposure`."""
        return (self.dark_current * u.Quantity(exposure).to(u.s)).to_value(
            u.electron
        )

    def variance(self, mean_electrons, exposure, n_pixels=1.0):
        """Variance (e-², référée à l'entrée) pour un signal moyen donné."""
        return _variance(
            u.Quantity(mean_electrons, u.electron).value,
            self.dark_electrons(exposure),
            n_pixels,
            self.bias_noise.value,
            self.gain,
            self.stochastic,
        )

    def sample(self, mean_electrons, exposure, rng=None, n_pixels=1.0):
        """Réalisation bruitée (e-, référée à l'entrée, dark soustrait)."""
        return _sample(
            u.Quantity(mean_electrons, u.electron).value,
            self.dark_electrons(exposure),
            n_pixels,
            self.bias_noise.value,
            self.gain,
            self.stochastic,
            np.random.default_rng(rng),
        )