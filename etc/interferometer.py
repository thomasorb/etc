from dataclasses import dataclass, field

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
