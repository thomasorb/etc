"""
Modèle de détecteur commun au spectrographe et au FTS.

Tout est exprimé en électrons *référés à l'entrée* (avant gain EM) : signal
et bruit sont directement comparables entre instruments.

Par pixel natif, par pose (n_pixels pixels natifs sommés si binning logiciel,
n_frames lectures par pose) :

  bruit de lecture : `bias_noise` est le bruit rms en sortie de l'amplificateur
      (électrons APRES gain, par pixel et par lecture). Référé à l'entrée il
      vaut bias_noise / G.
      Ex. fiche Nuvu : "EM < 0.1 e- @ 20 MHz" est la valeur déja référée à
      l'entrée au gain max (5000) -> sortie = 0.1 x 5000 = 500 e- rms
      (c'est un bruit rms, pas un niveau moyen : le niveau moyen est le bias,
      soustrait). Detector.hnu1024() fait cette conversion.

  fond : dark (e-/pixel/s) + CIC (e-/pixel/lecture, `cic`) ; niveau moyen
      soustrait, son bruit de Poisson reste.

  mode analogique (lineaire) : var = F2 (signal + fond) + n_pix n_f (bias/G)^2
      F2 = 2 si gain EM (facteur de bruit excedentaire), 1 sinon.

  comptage de photons (photon_counting=True, EMCCD seulement) : chaque pixel de
      chaque lecture est seuillé (0/1) : plus de bruit de lecture ni de F2,
      mais efficacité de détection pc_efficiency (91 % sur la fiche) et pertes
      de coïncidence aux flux élevés. Estimateur corrigé des coïncidences :
          var = N (exp(lambda) - 1),  N = n_pix n_f,
          lambda = (signal + p fond) / N  (e- détectés par pixel et lecture)
      A garder lambda << 1 (typiquement < 0.1-0.3).
"""

from __future__ import annotations

from dataclasses import dataclass, field
import warnings

import numpy as np

import astropy.units as u


def _n_frames(exposure_s, frame_time_s):
    if frame_time_s is None:
        return 1
    return max(1, int(np.ceil(exposure_s / frame_time_s)))


def _variance(mean_e, bg_e, n_pixels, n_frames, bias_out, gain, stochastic,
              photon_counting, p):
    mu = np.clip(np.asarray(mean_e, dtype=float), 0.0, None)
    if photon_counting:
        N = n_pixels * n_frames
        lam = (mu + p * bg_e) / N
        if np.max(lam) > 0.3:
            warnings.warn(
                f"comptage de photons : lambda max = {np.max(lam):.2f} "
                "e-/pixel/lecture (> 0.3) : coincidences importantes ; "
                "reduire le temps de lecture ou le flux par lecture.",
                stacklevel=3,
            )
        return N * np.expm1(lam)
    f2 = 2.0 if stochastic else 1.0
    return f2 * (mu + bg_e) + n_pixels * n_frames * (bias_out / gain) ** 2


def _sample(mean_e, bg_e, n_pixels, n_frames, bias_out, gain, stochastic,
            photon_counting, p, rng):
    mu = np.clip(np.asarray(mean_e, dtype=float), 0.0, None)
    if photon_counting:
        N = n_pixels * n_frames
        lam = (mu + p * bg_e) / N
        q = -np.expm1(-lam)  # P(au moins un e- detecte)
        k = np.asarray(rng.binomial(N, q), dtype=float)
        k = np.minimum(k, N - 1)  # evite l'infini
        est = -N * np.log1p(-k / N)  # correction de coincidences
        return est - p * bg_e
    n = np.asarray(rng.poisson(mu + bg_e), dtype=float)
    if stochastic:
        out = np.where(n > 0, rng.gamma(np.maximum(n, 1e-300), gain), 0.0)
        # registre a multiplication : sortie ~ Gamma(n, G)
    else:
        out = n
    out = out + rng.normal(0.0, np.sqrt(n_pixels * n_frames) * bias_out,
                           size=n.shape)
    return out / gain - bg_e


@dataclass(frozen=True)
class Detector:
    """
    Parameters
    ----------
    bias_noise : Quantity[electron]
        Bruit de lecture rms en SORTIE (apres gain), par pixel et par lecture.
    dark_current : Quantity[electron / s]
        Courant d'obscurité par pixel.
    cic : float
        Charges induites par l'horloge, e-/pixel/lecture (referees a l'entree).
    frame_time : Quantity[s] | None
        Duree d'une lecture. None : une seule lecture par pose.
    emccd_gain : float | None
        None : CCD classique. Sinon gain EM (>= 1) stochastique.
    photon_counting : bool
        Comptage de photons (EMCCD).
    pc_efficiency : float
        Probabilité de détection d'un électron en comptage de photons.
    """

    bias_noise: u.Quantity = field(default_factory=lambda: 0.0 * u.electron)
    dark_current: u.Quantity = field(
        default_factory=lambda: 0.0 * u.electron / u.s
    )
    cic: float = 0.0
    frame_time: u.Quantity | None = None
    emccd_gain: float | None = None
    photon_counting: bool = False
    pc_efficiency: float = 0.91

    def __post_init__(self):
        object.__setattr__(
            self, "bias_noise", u.Quantity(self.bias_noise, u.electron)
        )
        object.__setattr__(
            self, "dark_current",
            u.Quantity(self.dark_current, u.electron / u.s),
        )
        if self.frame_time is not None:
            object.__setattr__(self, "frame_time",
                               u.Quantity(self.frame_time).to(u.s))
        if self.emccd_gain is not None and self.emccd_gain < 1:
            raise ValueError("emccd_gain must be >= 1 (or None)")
        if self.photon_counting and self.emccd_gain is None:
            raise ValueError("photon_counting requires emccd_gain")

    # ------------------------------------------------------------------
    @classmethod
    def hnu1024(cls, model="gamma", gain=5000, photon_counting=True,
                fps=None, effective_read_noise=None):
        """Camera Nuvu HNu 1024 (fiche v3.4.7), mode EM. Valeurs lues dans le fichier caméra d'ORB
        (orb/data/camera.hnu1024.txt, voir etc.orb_data).

        model : 'alpha' | 'gamma' | 'omega'
        effective_read_noise : bruit de lecture EM referé a l'entrée au gain
            max 5000 (fiche : < 0.1 e-). Le bruit de sortie correspondant
            (0.1 x 5000 = 500 e- rms) est conservé fixe : a gain plus faible
            le bruit effectif a l'entrée vaut 500 / gain. None : EM_READ_NOISE du fichier.
        """
        from . import orb_data
        cam = lambda key: orb_data.camera_value("hnu1024", key, model)  # noqa: E731
        dark, cic, fps_max = cam("DARK"), cam("CIC"), cam("FPS_MAX")
        fps = fps_max if fps is None else fps
        if effective_read_noise is None:
            effective_read_noise = cam("EM_READ_NOISE")
        return cls(
            bias_noise=effective_read_noise * cam("EM_GAIN_MAX") * u.electron,
            dark_current=dark * u.electron / u.s,
            cic=cic,
            frame_time=(1.0 / fps) * u.s,
            emccd_gain=gain,
            photon_counting=photon_counting,
            pc_efficiency=cam("PC_EFFICIENCY"),
        )

    @classmethod
    def ccd(cls, read_noise=3.5, dark=0.002, frame_time=None):
        """CCD conventionnel, F² = 1, une lecture par pose (ou par frame_time s).
        SITELLE : 4,5 e⁻ (param_Sitelle.txt de l'ETC du CFHT) ; énoncé : 3,5 e⁻."""
        return cls(bias_noise=read_noise * u.electron, dark_current=dark * u.electron / u.s,
                   frame_time=None if frame_time is None else frame_time * u.s)

    @classmethod
    def emccd(cls, mode="pc", model="gamma", gain=5000, fps=None):
        """Nüvü HNü 1024 (hnu1024) en mode amplifié ('em', F² = 2) ou comptage ('pc', η = 0,91)."""
        if mode not in ("pc", "em"):
            raise ValueError("mode : 'pc' (comptage de photons) ou 'em' (amplifié)")
        return cls.hnu1024(model, gain=gain, photon_counting=(mode == "pc"), fps=fps)

    @classmethod
    def qcmos(cls, read_noise=0.27, dark=0.006, fps=5.0):
        """CMOS de type qCMOS (Hamamatsu ORCA-Quest, à vérifier) : 0,27 e⁻ rms (« ultra quiet »,
        ~5 im/s plein cadre), obscurité ~0,006 e⁻/pixel/s à -35 °C, pas de CIC, F² = 1."""
        return cls(bias_noise=read_noise * u.electron, dark_current=dark * u.electron / u.s,
                   frame_time=(1.0 / fps) * u.s)

    # ------------------------------------------------------------------
    @property
    def gain(self):
        return 1.0 if self.emccd_gain is None else float(self.emccd_gain)

    @property
    def stochastic(self):
        return self.emccd_gain is not None

    @property
    def detection_efficiency(self):
        """Facteur à appliquer au signal (électrons) avant le bruit."""
        return self.pc_efficiency if self.photon_counting else 1.0

    def n_frames(self, exposure):
        ft = None if self.frame_time is None else self.frame_time.value
        return _n_frames(u.Quantity(exposure).to_value(u.s), ft)

    def background_electrons(self, exposure, n_pixels=1.0):
        """Dark + CIC moyens (e-, referés à l'entrée) sur la pose, n_pixels."""
        t = u.Quantity(exposure).to_value(u.s)
        return n_pixels * (self.dark_current.value * t
                           + self.n_frames(exposure) * self.cic)

    def variance(self, mean_electrons, exposure, n_pixels=1.0):
        """Variance (e-², referée à l'entrée). `mean_electrons` : signal
        déjà multiplié par detection_efficiency."""
        return _variance(
            u.Quantity(mean_electrons, u.electron).value,
            self.background_electrons(exposure, n_pixels),
            n_pixels, self.n_frames(exposure),
            self.bias_noise.value, self.gain, self.stochastic,
            self.photon_counting, self.pc_efficiency,
        )

    def sample(self, mean_electrons, exposure, rng=None, n_pixels=1.0):
        """Réalisation bruitée (e-, referée à l'entrée, fond moyen soustrait)."""
        return _sample(
            u.Quantity(mean_electrons, u.electron).value,
            self.background_electrons(exposure, n_pixels),
            n_pixels, self.n_frames(exposure),
            self.bias_noise.value, self.gain, self.stochastic,
            self.photon_counting, self.pc_efficiency,
            np.random.default_rng(rng),
        )


# ======================================================================
# EMCCD lu trame par trame (modèle du plan de recherche, run_c1_v5)
# ======================================================================
# EMCCD lu trame par trame (balayage continu de THÉSÉE / iFTS compact).
# 
# `FramedEMCCD` hérite de `Detector` (inchangé) et change trois choses :
#   1. nombre de trames NON entier : n_trames = pose / t_trame (en moyenne,
#      une trame peut chevaucher deux échantillons stockés) ;
#   2. comptage de photons : nombre moyen d'événements par pixel et par trame
#          m = η x + CIC + D t_trame
#      (Detector applique η aussi au fond : m = η (x + CIC + D t)) ;
#      variance de l'estimateur corrigé des coïncidences, m̂ = -ln(1 - p̂) :
#          var = N (e^m - 1),  N = pixels x trames ;
#   3. `pixels_per_element` : pixels NATIFS par pixel de calcul de l'ETC
#      (élément de 3″ formé de binning² pixels de taille pixel_size, souvent
#      différente du pixel natif) ; le fond, la CIC et les coïncidences sont
#      comptés sur les pixels natifs.
# Mode amplifié (photon_counting=False) : var = F² (signal + fond)
# + N (bruit de lecture / G)², sur les pixels natifs.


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
