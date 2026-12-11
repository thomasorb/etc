"""
EMCCD lu trame par trame (balayage continu de THÉSÉE / iFTS compact).

`FramedEMCCD` hérite de `Detector` (inchangé) et change trois choses :
  1. nombre de trames NON entier : n_trames = pose / t_trame (en moyenne,
     une trame peut chevaucher deux échantillons stockés) ;
  2. comptage de photons : nombre moyen d'événements par pixel et par trame
         m = η x + CIC + D t_trame
     (Detector applique η aussi au fond : m = η (x + CIC + D t)) ;
     variance de l'estimateur corrigé des coïncidences, m̂ = -ln(1 - p̂) :
         var = N (e^m - 1),  N = pixels x trames ;
  3. `pixels_per_element` : pixels NATIFS par pixel de calcul de l'ETC
     (élément de 3″ formé de binning² pixels de taille pixel_size, souvent
     différente du pixel natif) ; le fond, la CIC et les coïncidences sont
     comptés sur les pixels natifs.
Mode amplifié (photon_counting=False) : var = F² (signal + fond)
+ N (bruit de lecture / G)², sur les pixels natifs.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import astropy.units as u

from .detector import Detector, _variance


def pc_efficiency(x, eta=0.91, cic=0.002, dark_per_frame=0.0):
    """Efficacité du comptage relative à un détecteur parfait (même QE) :
    SNR²_PC / SNR²_Poisson = η² x / (e^m - 1), m = η x + CIC + D t."""
    x = np.asarray(x, float)
    m = eta * x + cic + dark_per_frame
    return eta**2 * x / np.expm1(m)


def coincidence_factor(m):
    """(e^m - 1) / m : excès de variance dû aux coïncidences."""
    m = np.asarray(m, float)
    return np.expm1(m) / m


@dataclass(frozen=True)
class FramedEMCCD(Detector):
    pixels_per_element: float = 1.0

    @classmethod
    def hnu1024(cls, mode="pc", fps=16.7, cic=0.002, dark=0.0004, eta=0.91,
                read_noise_out=80.0, gain=5000, pixels_per_element=1.0):
        """Nüvü HNü 1024 (v5) : CIC 0,002, obscurité 0,0004 e⁻/pixel/s,
        η = 0,91 au seuil (G = 5000), bruit de lecture 80 e⁻ en sortie."""
        return cls(bias_noise=read_noise_out * u.electron, dark_current=dark * u.electron / u.s,
                   cic=cic, frame_time=(1.0 / fps) * u.s, emccd_gain=gain,
                   photon_counting=(mode == "pc"), pc_efficiency=eta,
                   pixels_per_element=pixels_per_element)

    @property
    def fps(self):
        return 1.0 / self.frame_time.to_value(u.s)

    def n_frames(self, exposure):
        return u.Quantity(exposure).to_value(u.s) / self.frame_time.to_value(u.s)

    def background_electrons(self, exposure, n_pixels=1.0):
        t = u.Quantity(exposure).to_value(u.s)
        return n_pixels * self.pixels_per_element * (
            self.dark_current.value * t + self.n_frames(exposure) * self.cic)

    def variance(self, mean_electrons, exposure, n_pixels=1.0):
        mu = np.clip(u.Quantity(mean_electrons, u.electron).value, 0.0, None)
        bg = self.background_electrons(exposure, n_pixels)
        N = n_pixels * self.pixels_per_element * self.n_frames(exposure)
        if self.photon_counting:
            return N * np.expm1((mu + bg) / N)
        return _variance(mu, bg, n_pixels * self.pixels_per_element, self.n_frames(exposure),
                         self.bias_noise.value, self.gain, self.stochastic, False, 1.0)

    def sample(self, mean_electrons, exposure, rng=None, n_pixels=1.0):
        rng = np.random.default_rng(rng)
        mu = np.clip(u.Quantity(mean_electrons, u.electron).value, 0.0, None)
        bg = self.background_electrons(exposure, n_pixels)
        if not self.photon_counting:
            return super().sample(mean_electrons, exposure, rng, n_pixels)
        N = max(1, int(round(n_pixels * self.pixels_per_element * self.n_frames(exposure))))
        q = -np.expm1(-(mu + bg) / N)
        k = np.minimum(np.asarray(rng.binomial(N, q), float), N - 1)
        return -N * np.log1p(-k / N) - bg
