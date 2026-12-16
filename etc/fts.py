"""
FTS (Michelson à balayage) : `Interferometer` (cas idéal, un pixel) et `ScanningInterferometer`
(modes d'observation réels), réunis depuis interferometer.py et fts_modes.py.

`ScanningInterferometer` hérite de `Interferometer` et ajoute des options,
toutes neutres par défaut sauf `cameras` (2, voir B6). Le mode de balayage
(scan_mode = 'step_scan' | 'continuous', scan_oversampling) est défini dans
`Interferometer` et la synthèse dans `Interferogram.from_spectrum`.

    oversample      A2/B : synthèse de l'interférogramme sur une grille
                    spectrale suréchantillonnée (raie hors centre de bin =
                    vrai sinc, Σp²/L² = 1). 1 = comportement d'origine.
    step, order     B3 : pas OPD imposé (ex. SITELLE SN3 : 2943 nm, ordre 8).
    cameras         B6 : 2 = deux sorties lues (tout le flux, lecture et
                    fond des deux caméras) ; 1 = une sortie (moitié du flux).
    frame_policy    A6/A7/B4 : 'detector' (cadence du détecteur, d'origine),
                    'per_step' (une image par pas ou par échantillon),
                    'optimal' (cadence minimale : >= 1 image par échantillon
                    et <= pc_lambda_max e-/pixel/image en comptage de photons),
                    'fixed' (caméra à cadence fixe fps_max, nombre d'images par
                    échantillon non entier : balayage continu, images
                    regroupées en OPD ; etc.tools.get_cube_params).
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
import astropy.units as u
from astropy.constants import h, c

from .spectrum import Spectrum
from .interferogram import Interferogram, fts_sampling, FWHM_SINC_COEFF
from .detector import Detector
from .common import LAMBDA_HALPHA, crop_to_bandwidth
from .constants import CONTINUOUS_OVERSAMPLING, LAMBDA_OIII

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

    # mode d'observation : 'step_scan' (pas à pas, d'origine) ou 'continuous'
    # (balayage continu : ordre 0 seulement, pas = Nyquist / scan_oversampling,
    # chaque échantillon intègre l'interférogramme sur un pas)
    scan_mode: str = "step_scan"

    # suréchantillonnage du pas de Nyquist : None ou 1 en step_scan ;
    # None -> CONTINUOUS_OVERSAMPLING (2) en continuous
    scan_oversampling: float | None = None

    def __post_init__(self):

        self.pixel_size = u.Quantity(self.pixel_size).to(u.arcsec)

        lo, hi = sorted(u.Quantity(b).to(u.AA).value for b in self.bandwidth)
        self.bandwidth = (lo * u.AA, hi * u.AA)

        if self.scan_mode not in ("step_scan", "continuous"):
            raise ValueError("scan_mode : 'step_scan' ou 'continuous'")
        if self.scan_mode == "step_scan" and self.scan_oversampling not in (None, 1):
            raise ValueError("step_scan : scan_oversampling doit valoir None ou 1")
        if self.scan_mode == "continuous":
            if self.order != 0:
                raise ValueError("balayage continu : seul l'ordre 0 est possible "
                                 f"(order={self.order})")
            if self.scan_oversampling is not None and self.scan_oversampling < 1:
                raise ValueError("scan_oversampling doit être >= 1")

    @property
    def oversampling(self):
        """Facteur de suréchantillonnage effectif du pas de Nyquist."""
        if self.scan_mode == "step_scan":
            return 1
        return (CONTINUOUS_OVERSAMPLING if self.scan_oversampling is None
                else self.scan_oversampling)

    @property
    def pixel_area(self):

        return (self.pixel_size * self.binning) ** 2

    # ==================================================
    # OPD max, Nyquist, nombre de pas, temps par pas
    # ==================================================

    @property
    def opd_max(self):
        """OPD pour une FWHM de la raie sinc = lambda0 / R (comme Spectrograph).

        FWHM_sigma = 1.20671 / (2 OPD_max)  =>  OPD_max = 1.20671 R / (2 sigma0)
        """
        sigma0 = (1 / LAMBDA_HALPHA).to(u.cm**-1)

        return (FWHM_SINC_COEFF * self.R_halpha / (2 * sigma0)).to(u.cm)

    @property
    def sampling(self):
        """(ordre, pas OPD, nombre de pas, indice ZPD) déduits de la bande,
        de l'ordre et de la résolution."""
        sigma_min = (1 / self.bandwidth[1]).to(u.cm**-1)
        sigma_max = (1 / self.bandwidth[0]).to(u.cm**-1)

        if self.scan_mode == "continuous":
            sigma_n = self.nyquist_margin * sigma_max
            return self._continuous_sampling((1 / (2 * sigma_n)).to(u.cm))

        return fts_sampling(
            sigma_min,
            sigma_max,
            self.opd_max,
            zpd_fraction=self.zpd_fraction,
            order=self.order,
            nyquist_margin=self.nyquist_margin,
        )

    def _continuous_sampling(self, nyquist_step):
        """Balayage continu (convention du notebook THÉSÉE/simulation.ipynb) :
        pas = Nyquist / k ; côté long = floor(OPD_max / pas) ; côté court =
        int(côté long x zpd_fraction / (1 - zpd_fraction)) ; total = somme."""
        step = (u.Quantity(nyquist_step).to(u.cm) / self.oversampling).to(u.cm)
        right = int((self.opd_max / step).decompose().value // 1)
        zf = self.zpd_fraction
        zpd = int(right * zf / (1.0 - zf) + 1e-9)
        return 0, step, right + zpd, zpd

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

        return Interferogram.from_spectrum(
            self._to_sigma_density(spec),
            **self._synthesis_kwargs(),
            modulation_efficiency=self.modulation_efficiency,
            meta={
                "instrument": self.name,
                "texp": u.Quantity(exposure_time).to(u.s),
            },
        )

    def _synthesis_kwargs(self):
        """Arguments d'échantillonnage pour Interferogram.from_spectrum."""
        order, opd_step, n_steps, zpd_index = self.sampling
        if self.scan_mode == "step_scan":
            return dict(opd_step=opd_step, n_steps=n_steps, zpd_index=zpd_index,
                        order=order)
        k = self.oversampling
        return dict(opd_step=opd_step * k, n_steps=n_steps, zpd_index=zpd_index,
                    order=order, scan_mode="continuous", oversampling=k)

    # ==================================================
    # Rapport du mode d'observation
    # ==================================================

    def scan_report(self, exposure_time, passes=(1, 2, 4), lines=None):
        """Paramètres du mode d'observation pour un cube de pose totale
        exposure_time (même contenu que compute_spice_observation_params du
        notebook THÉSÉE). Pas et OPD effectifs (pas de correction d'angle).
        L'OPD max et R utilisent le dernier échantillon réel, (n-1-zpd) pas."""
        T = u.Quantity(exposure_time, u.s).to_value(u.s)
        order, step, n, zpd = self.sampling
        k = self.oversampling
        st = step.to_value(u.nm)
        lines = lines or {"Halpha": LAMBDA_HALPHA, "OIII": LAMBDA_OIII}
        t1 = T / n
        return ScanParams(
            scan_mode=self.scan_mode, order=order,
            nyquist_step_nm=st * k, step_nm=st, oversampling=k,
            opd_max_cm=self.opd_max.to_value(u.cm), step_nb_right=n - zpd,
            zpd_index=zpd, step_nb=n, opd_min_nm=-zpd * st,
            opd_max_nm=(n - 1 - zpd) * st,
            nyquist_step_nb=(None if self.scan_mode == "step_scan" else
                             _nyq_count(self.opd_max.to_value(u.cm), st * k * 1e-7,
                                        zpd / max(n - zpd, 1))),
            cube_exposure_s=T,
            passes={p: (t1 / p, p / t1, st / t1 * p) for p in passes},
            resolution={name: float((u.Quantity(l, u.AA) / self.fwhm_at(l)).decompose())
                        for name, l in lines.items()})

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


# ======================================================================
# Rapport de balayage (THÉSÉE / iFTS compact)
# ======================================================================

def _nyq_count(opd_max_cm, nyq_step_cm, zpd_factor):
    right = int(opd_max_cm // nyq_step_cm)
    return right + int(right * zpd_factor + 1e-9)


@dataclass(frozen=True)
class ScanParams:
    """Paramètres d'un cube FTS (Interferometer.scan_report ou
    continuous_scan_params). Pas et OPD en nm."""
    scan_mode: str
    order: int
    nyquist_step_nm: float
    step_nm: float
    oversampling: float
    opd_max_cm: float               # OPD visée pour R(Hα)
    step_nb_right: int              # pas du côté long (total - zpd)
    zpd_index: int
    step_nb: int                    # total
    opd_min_nm: float
    opd_max_nm: float
    nyquist_step_nb: int | None     # nombre de pas au pas de Nyquist
    cube_exposure_s: float
    passes: dict                    # {n passes: (t_pas s, fps, vitesse nm/s)}
    resolution: dict                # {raie: R = lambda / FWHM}

    def report(self):
        s = []
        if self.scan_mode == "continuous":
            s += [f"(Nyquist step size: {self.nyquist_step_nm:.1f} nm)",
                  f"Oversampled step size: {self.step_nm:.2f} nm"]
        else:
            s += [f"step-scan, order {self.order}, step size: {self.step_nm:.2f} nm"]
        s += [f"OPD max: {abs(self.opd_max_cm):.3f} cm",
              f"step nb on the longest side: {self.step_nb_right}",
              f"total step nb: {self.step_nb}",
              f"OPD min: {self.opd_min_nm:.0f} nm, OPD max: {self.opd_max_nm:.0f} nm"]
        if self.nyquist_step_nb is not None:
            s.append(f"(Nyquist total step nb: {self.nyquist_step_nb})")
        names = {1: "one", 2: "two", 4: "four"}
        for p, (t, fps, v) in self.passes.items():
            line = (f"time per step ({names.get(p, p)}-pass mode): {t:.2f} s | "
                    f"fps: {fps:.1f}")
            if self.scan_mode == "continuous":
                line += f" | scan velocity {v:.0f} nm/s"
            s.append(line)
        for k, r in self.resolution.items():
            s.append(f"Resolution @{k}: {r:.0f}")
        return "\n".join(s)


def continuous_scan_params(lambda_min, cube_exposure_time, resolution_halpha,
                           oversampling=CONTINUOUS_OVERSAMPLING, zpd_index_factor=0.25,
                           theta=8.0, passes=(1, 2, 4), lines=None):
    """Réplique exacte de compute_spice_observation_params
    (THÉSÉE/simulation.ipynb), ordre 0, valeurs NOMINALES (avant correction
    d'angle, comme ORB). Pour un instrument de l'ETC, utiliser plutôt
    Interferometer(scan_mode='continuous', ...).scan_report(T).

    lambda_min          bord bleu nominal du filtre : Nyquist = lambda_min / 2.
    resolution_halpha   R = sigma / FWHM du sinc à Hα, à l'angle theta.
    zpd_index_factor    côté court = fraction du côté LONG (0,25 ;
                        équivaut à zpd_fraction = 0,2 de l'ETC).
    theta               angle d'incidence (deg) : corr = 1/cos(theta).

    Note : comme dans le notebook, OPD max et R sont donnés pour
    step_nb_right pas, alors que le dernier échantillon est à
    step_nb_right - 1 pas (écart relatif 1/step_nb_right sur R).
    """
    lam_min = u.Quantity(lambda_min, u.nm).to_value(u.nm)
    T = u.Quantity(cube_exposure_time, u.s).to_value(u.s)
    corr = 1.0 / np.cos(np.deg2rad(theta))
    lines = lines or {"Halpha": LAMBDA_HALPHA, "OIII": 500.7 * u.nm}
    nyq = lam_min / 2 * 1e-7                         # cm
    step = nyq / oversampling
    sigma_ha = 1e7 / LAMBDA_HALPHA.to_value(u.nm)
    opd_max = FWHM_SINC_COEFF / (2 * sigma_ha / resolution_halpha / corr)
    right = int(opd_max // step)
    zpd = int(right * zpd_index_factor)
    n = right + zpd
    t1 = T / n
    fwhm = FWHM_SINC_COEFF / (2 * right * step / corr)    # cm-1
    return ScanParams(
        scan_mode="continuous", order=0,
        nyquist_step_nm=nyq * 1e7, step_nm=step * 1e7, oversampling=oversampling,
        opd_max_cm=opd_max, step_nb_right=right, zpd_index=zpd, step_nb=n,
        opd_min_nm=-zpd * step * 1e7, opd_max_nm=right * step * 1e7,
        nyquist_step_nb=_nyq_count(opd_max, nyq, zpd_index_factor),
        cube_exposure_s=T, passes={p: (t1 / p, p / t1, step * 1e7 / t1 * p) for p in passes},
        resolution={k: 1e7 / u.Quantity(l, u.nm).to_value(u.nm) / fwhm for k, l in lines.items()})


# ======================================================================
# ScanningInterferometer et outils des modes d'observation
# ======================================================================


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


@dataclass(frozen=True)
class FixedRateDetector(Detector):
    """Camera read at a fixed frame rate whatever the sample duration
    (continuous scan: frames are binned in OPD afterwards). The number of
    frames per sample is exposure / frame_time, not rounded."""

    def n_frames(self, exposure):
        return u.Quantity(exposure).to_value(u.s) / self.frame_time.to_value(u.s)

    @classmethod
    def from_detector(cls, det, fps):
        kw = {f.name: getattr(det, f.name) for f in dataclasses.fields(Detector)}
        kw["frame_time"] = (1.0 / float(fps)) * u.s
        return cls(**kw)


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
        if self.frame_policy not in ("detector", "per_step", "optimal", "fixed"):
            raise ValueError("frame_policy : 'detector', 'per_step', 'optimal' ou 'fixed'")
        if self.frame_policy == "fixed" and self.binning_mode == "chip":
            raise ValueError("frame_policy='fixed' : binning logiciel seulement")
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
        if self.scan_mode == "continuous":     # pas imposé = pas de Nyquist
            return self._continuous_sampling(self.step)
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
        me = self.modulation_efficiency if self.me_curve is None else self._me_on
        return Interferogram.from_spectrum(
            self._to_sigma_density(spec), **self._synthesis_kwargs(),
            modulation_efficiency=me, grid_oversample=self.oversample,
            meta={"instrument": self.name, "texp": u.Quantity(exposure_time).to(u.s)})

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
        elif self.frame_policy == "fixed":
            det = FixedRateDetector.from_detector(det, self.fps_max)
        elif self.frame_policy == "optimal":
            per_pix = rate * (nb2 if self.binning_mode == "chip" else 1)
            ft, ok = optimal_frame_time(per_pix, ts, det.photon_counting,
                                        self.pc_lambda_max, self.fps_max)
            info["pc_ok"] = ok
            nf = int(np.ceil(ts / ft - 1e-9))
            # ceil() peut dépasser fps_max (ex. 0,311 s x 16,7 = 5,19 -> 6
            # images = 19,3 im/s) : on plafonne au nombre entier d'images
            # que la caméra peut réellement lire pendant l'échantillon.
            nf_max = max(1, int(np.floor(ts * self.fps_max + 1e-9)))
            if nf > nf_max:
                nf = nf_max
                if det.photon_counting:
                    info["pc_ok"] = False
            det = dataclasses.replace(det, frame_time=(ts / nf) * (1 + 1e-9) * u.s)
        if self.binning_mode == "chip":
            det = ChipBinnedDetector.from_detector(det, nb2)
        nf = det.n_frames(ts * u.s)
        info.update(frames_per_step=nf, n_images=nf * self.n_steps,
                    frame_time_s=ts / nf, cadence_hz=nf / ts)
        if self.frame_policy == "fixed" and nf < 1 - 1e-9:
            warnings.warn(f"cadence fixe {self.fps_max:g} im/s : {nf:.3g} image par échantillon de "
                          f"{ts:.4g} s (< 1) : balayage trop rapide pour la caméra.", stacklevel=3)
        self._check_frames(det, info, rate * (nb2 if self.binning_mode == "chip" else 1))
        return det, info

    def _check_frames(self, det, info, per_pix):
        """Avertit quand les paramètres demandent l'impossible à la caméra :
        cadence > fps_max, ou comptage de photons au-dessus de pc_lambda_max."""
        if det.frame_time is None:      # CCD lu une fois par pas : rien à vérifier
            return
        cad = info["cadence_hz"]
        if cad > self.fps_max * (1 + 1e-6):
            if info["frames_per_step"] == 1:
                why = (f"un échantillon dure {info['t_step_s']:.4g} s < 1/fps_max = "
                       f"{1 / self.fps_max:.4g} s : balayage trop rapide pour la caméra")
            else:
                why = (f"{info['frames_per_step']} images par échantillon de "
                       f"{info['t_step_s']:.4g} s (frame_policy='{self.frame_policy}')")
            warnings.warn(f"cadence demandée {cad:.3g} im/s > fps_max = {self.fps_max:g} im/s "
                          f"({why}).", stacklevel=3)
        if det.photon_counting:
            lam = per_pix * info["frame_time_s"] * det.pc_efficiency
            info["pc_lambda_mean"] = lam
            if lam > self.pc_lambda_max * (1 + 1e-6):
                warnings.warn(
                    f"comptage de photons : {lam:.3g} e-/pixel/image en moyenne > "
                    f"pc_lambda_max = {self.pc_lambda_max:g} à {cad:.3g} im/s (plafond "
                    f"{self.fps_max:g} im/s) : coïncidences ; réduire le flux par pixel "
                    "ou augmenter la cadence (ROI).", stacklevel=3)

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
