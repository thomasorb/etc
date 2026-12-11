"""
Vérifications de l'ETC (branche etc-verif), voir ~/Astro/Poste ULaval/code_etc/niches/VERIF_ETC.md.

Chaque test donne la valeur attendue, la tolérance et la source.
Les écarts connus et non corrigés sont marqués xfail(strict=True) : ils
échoueront (XPASS -> échec) dès qu'ils seront corrigés, ce qui force la mise
à jour du rapport.

Lancer :  python -m pytest tests/test_verif_etc.py -q
"""

import dataclasses

import numpy as np
import pytest
from pathlib import Path
import astropy.units as u
from astropy.constants import h, c

from etc.spectrum import Spectrum
from etc.fts import Interferometer
from etc.interferogram import FWHM_SINC_COEFF, fts_sampling
from etc.telescope import Telescope
from etc.detector import Detector
from etc.snr import line_snr_fit
from etc.common import LAMBDA_HALPHA

FU = u.erg / u.s / u.cm**2 / u.AA / u.arcsec**2
WL = np.arange(6400.0, 6900.0, 0.005) * u.AA
TEL = Telescope(collecting_area=1 * u.m**2)
T = 1000 * u.s
SN3 = (6470 * u.AA, 6850 * u.AA)
SIGMA_HA = (1 / LAMBDA_HALPHA).to_value(u.cm**-1)


def scene(fc, lines=()):
    """Continu plat fc (erg/s/cm²/Å/arcsec²) + raies (lam Å, flux, sigma Å)."""
    f = np.full(WL.shape, fc)
    for lam, F, s in lines:
        f = f + F * np.exp(-0.5 * ((WL.value - lam) / s) ** 2) / (np.sqrt(2 * np.pi) * s)
    return Spectrum(wavelength=WL, flux=f * FU, native_fwhm=None)


def fts(**kw):
    base = dict(throughput=0.35, R_halpha=5000, bandwidth=SN3,
                pixel_size=1 * u.arcsec, detector=Detector(), order=None,
                zpd_fraction=0.0)
    base.update(kw)
    return Interferometer(**base)


def unresolved_line_snr(ins, offset_bins=0.0, fc=1e-17, fl=5e-18):
    """SNR (ajustement) d'une raie non résolue placée à offset_bins d'un
    centre de bin, et la référence analytique L/sqrt(2 N_tot)."""
    lb = ins.observe(scene(fc), TEL, T).wavelength.to_value(u.AA)
    i = np.argmin(np.abs(lb - 6562.8))
    lam = lb[i] + offset_bins * (lb[i + 1] - lb[i])
    full = scene(fc, [(lam, fl, 0.01)])
    line = scene(0.0, [(lam, fl, 0.01)])
    obs = ins.observe(full, TEL, T)
    tpl = ins.observe(line, TEL, T)
    N = ins.detected_spectrum(full, TEL, T).flux.value.sum()
    L = ins.detected_spectrum(line, TEL, T).flux.value.sum()
    fw = ins.fwhm_at(lam * u.AA)
    snr = line_snr_fit(obs, [tpl], [fw], background=False)
    p = tpl.flux.value
    return snr, L / np.sqrt(2 * N), np.sum(p**2) / L**2


# ======================================================================
# A1. Bilan de photons et deux sorties
# ======================================================================

def test_a1_transmission_on_total_flux():
    """Électrons détectés = F·Δλ·Ω·A·η·t/(hc/λ) : la transmission s'applique
    UNE fois au flux total (les deux sorties ensemble).
    Attendu 1, tolérance 1e-3. Source : intégrale analytique."""
    ins = fts()
    det = ins.detected_spectrum(scene(1e-17), TEL, T).flux.value.sum()
    lam_eff = 0.5 * (SN3[0] + SN3[1])
    ana = (1e-17 * FU * (SN3[1] - SN3[0]) * u.arcsec**2 * TEL.collecting_area
           * 0.35 * T / (h * c / lam_eff)).decompose().value
    assert det / ana == pytest.approx(1.0, rel=1e-3)


def test_a1_interferogram_noise_is_sqrt_ntot():
    """Somme des variances des pas = N_tot : le bruit est celui de I1 + I2
    (√(N1+N2) = √N_tot). Attendu 1, tolérance 0,5 %.
    Source : Poisson sur les deux sorties."""
    ins = fts()
    sc = scene(1e-17)
    n_tot = ins.detected_spectrum(sc, TEL, T).flux.value.sum()
    itf = ins.make_interferogram(sc, TEL, T).with_noise_model(
        Detector(), ins.exposure_per_step(T))
    assert itf._var().sum() / n_tot == pytest.approx(1.0, rel=5e-3)


def test_a1_full_modulation_two_outputs():
    """Raie monochromatique : max = 2 x moyenne, min = 0. L'amplitude modulée
    vaut tout le flux, comme I1 - I2 avec I1 + I2 = DC (signal modulé doublé
    par rapport à une seule sortie). Tolérance 1 % sur max/moy, 1e-3 sur min/moy.
    Source : I1,2 = (S/2)(1 ± cos)."""
    ins = fts()
    lb = ins.observe(scene(1e-17), TEL, T).wavelength.to_value(u.AA)
    lam = lb[np.argmin(np.abs(lb - 6562.8))]
    sig = ins.make_interferogram(scene(0, [(lam, 1e-16, 0.01)]), TEL, T).signal.value
    assert sig.max() / sig.mean() == pytest.approx(2.0, rel=1e-2)
    assert sig.min() / sig.mean() == pytest.approx(0.0, abs=1e-3)


def test_a1_snr_unresolved_centered():
    """Raie non résolue centrée sur un bin, limitée par le fond (L/N ~ 1e-3),
    interférogramme unilatéral (défaut des niches) :
    SNR(ajustement) = L / sqrt(2 N_tot). Tolérance 5 %.
    Source : énoncé A1 (facteur √2 de la composante non modulée)."""
    snr, ref, _ = unresolved_line_snr(fts(zpd_fraction=0.0))
    assert snr / ref == pytest.approx(1.0, rel=0.05)


# ======================================================================
# A2. Échantillonnage (écart trouvé pendant A1)
# ======================================================================

@pytest.mark.xfail(strict=True, reason=(
    "ÉCART A2 : Interferogram.from_spectrum ramène le spectre d'entrée sur la "
    "grille des bins de sortie ; une raie à mi-bin devient deux demi-raies "
    "(Σp²/L² = 0,50, SNR x0,71) au lieu d'un sinc (Σp²/L² = 1)."))
def test_a2_sum_p2_independent_of_position():
    """Σp²/L² = 1 pour une raie non résolue, quelle que soit sa position.
    Tolérance 5 %. Source : Parseval pour un sinc échantillonné à Nyquist."""
    ins = fts()
    for off in np.arange(0.0, 1.0, 0.1):
        _, _, s2 = unresolved_line_snr(ins, offset_bins=off)
        assert s2 == pytest.approx(1.0, rel=0.05), off


# ======================================================================
# A5. Step-scan de SITELLE
# ======================================================================

def test_a5_orbs_fold_order_and_step():
    """Ordre maximal et pas, bande SN3 647-685 nm : n = 17, δx = (n+1) λmin / 2
    = 5,823 µm. Tolérance 0,5 % sur δx.
    Source : Martin et al., ORBS, éq. 25-27."""
    smin, smax = 1e8 / 6850, 1e8 / 6470
    order, step, _, _ = fts_sampling(smin / u.cm, smax / u.cm, 1 * u.mm,
                                     zpd_fraction=0.0, order=None)
    assert order == 17
    assert step.to_value(u.um) == pytest.approx(18 * 0.647 / 2, rel=5e-3)


def test_a5_mpd_convention():
    """Convention de R : l'ETC fixe MPD = 1,2067 R / (2 σ) (R = λ / FWHM du
    sinc), ORBS (énoncé) MPD = R / (2 σ). Rapport attendu 1,2067 ± 0,1 %.
    Source : fts.Interferometer.opd_max ; énoncé A5 (1,64 mm)."""
    ins = fts(R_halpha=5000)
    mpd_orbs = 5000 / (2 * SIGMA_HA) * u.cm
    assert (ins.opd_max / mpd_orbs).decompose().value == pytest.approx(
        FWHM_SINC_COEFF, rel=1e-3)
    assert mpd_orbs.to_value(u.mm) == pytest.approx(1.64, rel=0.01)


@pytest.mark.parametrize("R_center, band, expected", [
    (5000, (6470, 6850), 286),   # SN3, énoncé : ≈ 280
    (1000, (4820, 5130), 64),    # SN2, énoncé : ≈ 64
])
def test_a5_steps_orbs_convention(R_center, band, expected):
    """Nombre de pas avec la convention ORBS (R au centre du filtre,
    MPD = R/(2σc)), obtenu dans l'ETC en passant R_FWHM = R/1,2067.
    Tolérance 5 % : l'ETC place σ_N au milieu de l'intervalle admissible,
    pas exactement à δx = (n+1) λmin / 2 (SN2 : 66 au lieu de 64).
    Source : énoncé A5."""
    lo, hi = band
    sc = 0.5 * (1e8 / lo + 1e8 / hi)
    R_ha = R_center * SIGMA_HA / sc / FWHM_SINC_COEFF
    ins = fts(R_halpha=R_ha, bandwidth=(lo * u.AA, hi * u.AA))
    assert ins.n_steps == pytest.approx(expected, rel=0.05)


def test_a5_cfht_etc_steps():
    """ETC du CFHT (etc.cfht.hawaii.edu/sit, consulté le 2026-11-27) : SN3,
    R = 5000 à 656,3 nm -> 842 pas. Ses fichiers donnent ordre 8 pour SN3
    (SN3_param.txt) ; 842 = MPD(1,2067 R / 2σ) / δx / (1 - 0,2) + 1, soit
    20 % d'interférogramme du côté négatif. Reproduit dans l'ETC avec order=8,
    zpd_fraction=0,2. Tolérance 5 % (l'ETC place σ_N au milieu de
    l'intervalle admissible, le CFHT à λ = 654 nm)."""
    ins = fts(R_halpha=5000, order=8, zpd_fraction=0.2,
              bandwidth=(6480 * u.AA, 6850 * u.AA))
    assert ins.n_steps == pytest.approx(842, rel=0.05)


def test_a5_photon_snr_independent_of_steps():
    """À SNR photonique, le temps de pose total ne dépend pas du nombre de
    pas : ordre max (17) et ordre 8 donnent le même SNR pour une raie
    centrée. Tolérance 5 %. Source : énoncé A5."""
    s17, r17, _ = unresolved_line_snr(fts(order=None))
    s8, r8, _ = unresolved_line_snr(fts(order=8, bandwidth=(6480 * u.AA, 6850 * u.AA)))
    assert fts(order=8).n_steps > 1.5 * fts(order=None).n_steps
    assert (s17 / r17) == pytest.approx(s8 / r8, rel=0.05)


def test_a5_read_noise_scales_with_steps():
    """Le bruit de lecture, lui, croît avec le nombre de pas : variance
    ajoutée = n_pas x n_pix x σ_lect² (une lecture par pas).
    Tolérance 1 %. Source : detector._variance."""
    sc = scene(1e-17)
    out = []
    for order in (None, 8):
        ins = fts(order=order, detector=Detector(bias_noise=3.5 * u.electron),
                  bandwidth=(6480 * u.AA, 6850 * u.AA))
        ideal = fts(order=order, bandwidth=(6480 * u.AA, 6850 * u.AA))
        itf = ins.make_interferogram(sc, TEL, T)
        v_read = (itf.with_noise_model(ins.detector, ins.exposure_per_step(T))._var().sum()
                  - itf.with_noise_model(ideal.detector, ins.exposure_per_step(T))._var().sum())
        out.append((ins.n_steps, v_read))
    for n, v in out:
        assert v == pytest.approx(n * 3.5**2, rel=1e-2)


# ======================================================================
# A6. Balayage continu (THÉSÉE, compact)
# ======================================================================

MULTI = (3717.0 * u.AA, 6743.0 * u.AA)  # [OII] à [SII], bandes ±300 km/s


def test_a6_same_mpd_as_sitelle():
    """Même MPD que SITELLE à R(Hα) égal, quelle que soit la bande.
    Tolérance 1e-9. Source : opd_max ne dépend que de R(Hα)."""
    a = fts(bandwidth=MULTI)
    b = fts(bandwidth=SN3)
    assert a.opd_max.to_value(u.cm) == pytest.approx(b.opd_max.to_value(u.cm), rel=1e-9)


def test_a6_nyquist_over_full_multiband_extent():
    """Toute l'étendue multibande tient dans un seul ordre :
    n σ_N <= σ_min et σ_max <= (n+1) σ_N. Source : énoncé A6."""
    ins = fts(bandwidth=MULTI)
    order, step, _, _ = ins.sampling
    sn = 1 / (2 * step.to_value(u.cm))
    smin, smax = 1e8 / MULTI[1].value, 1e8 / MULTI[0].value
    assert order * sn <= smin * (1 + 1e-9)
    assert smax <= (order + 1) * sn * (1 + 1e-9)


def test_a6_emccd_frames_per_sample():
    """L'ETC lit l'EMCCD à cadence fixe (16,7 im/s, Detector.hnu1024) :
    n_images par échantillon = ceil(t_éch x 16,7). En balayage continu à une
    image par échantillon, il faut fps = n_éch / T (option existante `fps`).
    Source : detector._n_frames ; énoncé A6."""
    d = Detector.hnu1024("gamma", gain=5000, photon_counting=False)
    assert d.n_frames(7.82 * u.s) == int(np.ceil(7.82 * 16.7))
    d1 = dataclasses.replace(d, frame_time=7.82 * u.s)
    assert d1.n_frames(7.82 * u.s) == 1


@pytest.mark.xfail(strict=True, reason=(
    "ÉCART mineur : _n_frames = ceil(t / frame_time) sans tolérance ; avec "
    "fps = 1/t l'arrondi flottant donne 2 images au lieu de 1."))
def test_a6_fps_roundtrip_one_frame():
    """fps = 1 / t_éch doit donner exactement 1 image par échantillon.
    Source : definition de Detector.hnu1024(fps=...)."""
    d = Detector.hnu1024("gamma", gain=5000, photon_counting=False, fps=1 / 7.82)
    assert d.n_frames(7.82 * u.s) == 1


# ======================================================================
# A5. Validation externe : courbes précalculées de l'ETC du CFHT
# ======================================================================

def _cfht_halpha_ratio(R):
    """Rapport SNR(ETC, ajustement) / SNR(CFHT) pour Hα dans SN3, et Σp²/L².

    Cas CFHT (page SITELLE_etc.php, section « Pre-computed values », consultée
    le 2026-11-27 ; l'ETC en ligne renvoie une erreur 500) : région HII,
    Hα = 1e-13 erg/s/cm²/arcsec², log(O/H) = 8,39, sans fond, AM 1,2,
    seeing 0,8″, Lune 20 %, sans apodisation, 5 s par pas,
    N_pas = 0,273 R ; SNR² = 24 R + 620 (R < 2000).
    ETC : 8,2 m², transmission 0,40 (0,5 x 0,8 de param_Sitelle.txt),
    pixel 0,3223″, CCD 4,5 e⁻, ordre 8, ZPD 20 %, ciel SkyCalc sombre,
    raies de EmissionLineSpectrum.hii_region.
    """
    import contextlib, io, warnings
    from etc.sky import SkySpectrum
    from etc.emission import EmissionLineSpectrum
    from etc.common import crop_to_bandwidth
    global _SKY_CFHT
    if "_SKY_CFHT" not in globals():
        with contextlib.redirect_stdout(io.StringIO()), warnings.catch_warnings():
            warnings.simplefilter("ignore")
            _SKY_CFHT = crop_to_bandwidth(SkySpectrum.dark().to_energy_flux(),
                                          (6400 * u.AA, 6900 * u.AA))
    sky = _SKY_CFHT
    SB = u.erg / u.s / u.cm**2 / u.arcsec**2
    full = sky._clone(flux=sky.flux + EmissionLineSpectrum.hii_region(
        sky.wavelength, 1e-13 * SB).flux)
    one = sky._clone(flux=EmissionLineSpectrum.from_lines(
        sky.wavelength, [(6562.8 * u.AA, 1e-13 * SB)]).flux)
    ins = Interferometer(throughput=0.40, R_halpha=R, bandwidth=(6480 * u.AA, 6850 * u.AA),
                         pixel_size=0.3223 * u.arcsec, order=8, zpd_fraction=0.2,
                         detector=Detector(bias_noise=4.5 * u.electron))
    tel = Telescope(collecting_area=8.2 * u.m**2)
    Tt = 0.273 * R * 5.0 * u.s
    obs = ins.observe(full, tel, Tt)
    tpl = ins.observe(one, tel, Tt)
    snr = line_snr_fit(obs, [tpl], [ins.fwhm_at(6562.8 * u.AA)])
    L = ins.detected_spectrum(one, tel, Tt).flux.value.sum()
    s2 = np.sum(tpl.flux.value ** 2) / L**2
    return snr / np.sqrt(24 * R + 620), s2


def test_a5_cfht_curve_shape():
    """La dépendance en R de la courbe CFHT (SNR² = 24 R + 620) est
    reproduite : une fois corrigé l'effet d'échantillonnage A2 (division
    par √(Σp²/L²)), le rapport ETC/CFHT est constant de R = 600 à 1800.
    Tolérance 3 %. Source : voir _cfht_halpha_ratio."""
    norm = [r / np.sqrt(s2) for r, s2 in map(_cfht_halpha_ratio, (600, 1000, 1400, 1800))]
    assert np.ptp(norm) / np.mean(norm) < 0.03


# ======================================================================
# Courbes réelles de SITELLE (ORB) : etc/sitelle.py
# ======================================================================

TABLE2 = {  # Martin et al. 2021 (ORBS), table 2 ; le « t » de la table vaut t x ME
    "SN1": dict(t_atm=0.73, t_tel=0.86, t_opt=0.67, QE=0.69, ME=0.76, t_x_ME=0.21),
    "SN2": dict(t_atm=0.89, t_tel=0.85, t_opt=0.66, QE=0.88, ME=0.82, t_x_ME=0.34),
    "SN3": dict(t_atm=0.95, t_tel=0.81, t_opt=0.65, QE=0.92, ME=0.84, t_x_ME=0.37),
}


@pytest.mark.parametrize("filt", ["SN1", "SN2", "SN3"])
def test_sitelle_curves_reproduce_table2(filt):
    """Les courbes importées d'ORB redonnent la table 2 de Martin et al. (2021)
    (moyennes dans la bande passante, masse d'air 1). Tolérance ±0,02 en
    absolu. NB : « t » de la table = t x ME (vérifié pour SN1, SN2, SN3)."""
    from etc import sitelle
    m = sitelle.mean_terms(filt)
    for k, v in TABLE2[filt].items():
        assert m[k] == pytest.approx(v, abs=0.02), k


def _cfht_halpha_ratio_orb(R):
    """Comme _cfht_halpha_ratio, mais avec les courbes réelles de SITELLE
    (t(λ) à masse d'air 1,2, deux caméras, ME(λ) d'ORB), 8,17 m²."""
    import contextlib, io, warnings
    from etc.sky import SkySpectrum
    from etc.emission import EmissionLineSpectrum
    from etc.common import crop_to_bandwidth
    from etc import sitelle
    global _SKY_CFHT
    if "_SKY_CFHT" not in globals():
        _cfht_halpha_ratio(1000)
    sky = _SKY_CFHT
    SB = u.erg / u.s / u.cm**2 / u.arcsec**2
    full = sky._clone(flux=sky.flux + EmissionLineSpectrum.hii_region(
        sky.wavelength, 1e-13 * SB).flux)
    one = sky._clone(flux=EmissionLineSpectrum.from_lines(
        sky.wavelength, [(6562.8 * u.AA, 1e-13 * SB)]).flux)
    t = sitelle.transmission("SN3", sky.wavelength, airmass=1.2)
    ins = Interferometer(throughput=1.0, R_halpha=R, bandwidth=(6480 * u.AA, 6850 * u.AA),
                         pixel_size=0.3223 * u.arcsec, order=8, zpd_fraction=0.2,
                         detector=Detector(bias_noise=4.5 * u.electron))
    tel = Telescope(collecting_area=8.17 * u.m**2)
    Tt = 0.273 * R * 5.0 * u.s
    obs = ins.observe(sitelle.apply_transmission(full, t), tel, Tt)
    one_t = sitelle.apply_transmission(one, t)
    tpl = ins.observe(one_t, tel, Tt)
    me = float(sitelle.modulation_efficiency(6562.8 * u.AA))
    snr = line_snr_fit(obs, [tpl], [ins.fwhm_at(6562.8 * u.AA)]) * me
    L = ins.detected_spectrum(one_t, tel, Tt).flux.value.sum()
    s2 = np.sum(tpl.flux.value ** 2) / L**2
    return snr / np.sqrt(24 * R + 620), s2


def test_a5_cfht_curve_shape_orb_curves():
    """Même test de forme avec les courbes ORB : rapport corrigé de A2
    constant de R = 600 à 1800, tolérance 3 %."""
    norm = [r / np.sqrt(s2) for r, s2 in map(_cfht_halpha_ratio_orb, (600, 1000, 1400, 1800))]
    assert np.ptp(norm) / np.mean(norm) < 0.03


@pytest.mark.xfail(strict=True, reason=(
    "ÉCART A5 : normalisation. Avec les courbes ORB, SNR(ETC)/SNR(CFHT) corrigé "
    "de A2 = 1,30 (1,51 avec t = 0,40 et ME = 1). Le reste n'est pas expliqué "
    "(gabarit HII et continu nébulaire du CFHT, définition du SNR « continu »)."))
def test_a5_cfht_curve_normalisation():
    """SNR(ETC) = SNR(CFHT) à ±20 % (énoncé A5), après correction A2,
    avec les courbes réelles de SITELLE."""
    r, s2 = _cfht_halpha_ratio_orb(1000)
    assert r / np.sqrt(s2) == pytest.approx(1.0, rel=0.20)


# ======================================================================
# Outils communs (B) : ScanningInterferometer
# ======================================================================

def sfts(**kw):
    from etc.fts import ScanningInterferometer
    base = dict(throughput=0.35, R_halpha=5000, bandwidth=SN3, pixel_size=1 * u.arcsec,
                detector=Detector(), order=None, zpd_fraction=0.0, cameras=2)
    base.update(kw)
    return ScanningInterferometer(**base)


def test_b_default_scanning_equals_interferometer():
    """Non-régression : ScanningInterferometer par défaut (oversample 1,
    deux sorties, détecteur idéal) = Interferometer. Tolérance 1e-12."""
    a = unresolved_line_snr(fts(), 0.37)
    b = unresolved_line_snr(sfts(), 0.37)
    assert a[0] == pytest.approx(b[0], rel=1e-12)


# ======================================================================
# A2. Correction par suréchantillonnage
# ======================================================================

def test_a2_fixed_with_oversample():
    """Avec oversample=4, Σp²/L² = 1 à ±2 % pour toute position de la raie
    (0 à 0,9 bin par pas de 0,1). Source : Parseval pour un sinc."""
    ins = sfts(oversample=4)
    for off in np.arange(0.0, 1.0, 0.1):
        _, _, s2 = unresolved_line_snr(ins, offset_bins=off)
        assert s2 == pytest.approx(1.0, abs=0.02), off


# ======================================================================
# A3. Raies résolues : enveloppe de cohérence
# ======================================================================

def test_a3_coherence_envelope():
    """Raie gaussienne σ_v = 20 km/s : l'enveloppe de la partie modulée de
    l'interférogramme suit exp(-2π² σ_σ² x²), σ_σ = σ0 v/c. Comparée entre
    20 % et 80 % de la MPD, tolérance 3 %. Source : transformée de Fourier
    d'une gaussienne."""
    from scipy.signal import hilbert
    lam0 = 6562.8
    ins = sfts(oversample=8, order=0, bandwidth=(6300 * u.AA, 6850 * u.AA))
    s_kms = 20.0
    sig_lam = lam0 * s_kms / 299792.458
    itf = ins.make_interferogram(scene(0.0, [(lam0, 1e-15, sig_lam)]), TEL, T)
    y = itf.signal.value - itf.signal.value.mean()
    env = np.abs(hilbert(y))
    x = itf.opd.to_value(u.cm)
    s_sigma = (1e8 / lam0) * s_kms / 299792.458
    model = np.exp(-2 * np.pi**2 * s_sigma**2 * x**2)
    sel = (x > 0.2 * x.max()) & (x < 0.8 * x.max())
    ref = env[(x > 0.05 * x.max()) & (x < 0.1 * x.max())].mean() / model[(x > 0.05 * x.max()) & (x < 0.1 * x.max())].mean()
    assert np.max(np.abs(env[sel] / ref / model[sel] - 1)) < 0.03


# ======================================================================
# A4. R(λ) à Δσ constant
# ======================================================================

def test_a4_resolution_scales_as_one_over_lambda():
    """R(λ) = R(Hα) λ_Hα / λ dans un cube (Δσ constant). Tolérance 1 %.
    Source : énoncé A4."""
    from etc.fts import resolution_table
    ins = sfts(R_halpha=3500, order=0, bandwidth=(3700 * u.AA, 6760 * u.AA), zpd_fraction=0.2)
    lines = {"Ha": 6562.8, "NII": 6583.45, "SII": 6716.44, "Hb": 4861.33,
             "OIII": 5006.84, "OII": 3727.4}
    tab = resolution_table(ins, {k: v * u.AA for k, v in lines.items()})
    for k, lam in lines.items():
        assert tab[k] == pytest.approx(3500 * 6562.8 / lam, rel=0.01), k


# ======================================================================
# A7. EMCCD
# ======================================================================

def test_a7_emccd_models():
    """Mode amplifié : var = 2 (signal + fond) + n_pix n_img (σ_lect/G)².
    Comptage : efficacité 0,91 ; var = N (exp(λ) - 1), N = n_pix n_img.
    CIC et obscurité par image et par pixel. Source : detector.py (fiche
    Nüvü HNu 1024 v3.4.7)."""
    from etc.detector import Detector
    emccd = Detector.emccd
    em, pc = emccd("em"), emccd("pc")
    t = 1.0 * u.s
    nf = em.n_frames(t)
    bg = em.background_electrons(t, n_pixels=4)
    assert bg == pytest.approx(4 * (0.002 * 1.0 + nf * 0.0015))
    assert em.variance(100.0, t, n_pixels=4) == pytest.approx(
        2 * (100 + bg) + 4 * nf * (500 / 5000) ** 2)
    assert pc.detection_efficiency == 0.91
    N = 4 * nf
    lam = (91.0 + 0.91 * bg) / N
    assert pc.variance(91.0, t, n_pixels=4) == pytest.approx(N * np.expm1(lam))


def test_a7_chip_vs_software_binning():
    """Binning sur la puce (option) : une lecture et un CIC par superpixel ;
    obscurité de tous les pixels. Binning logiciel (défaut) : par pixel.
    Source : définition, énoncé A7."""
    from etc.fts import ChipBinnedDetector
    from etc.detector import Detector
    emccd = Detector.emccd
    em = emccd("em")
    chip = ChipBinnedDetector.from_detector(em, 16)
    t = 1.0 * u.s
    nf = em.n_frames(t)
    soft = em.variance(0.0, t, n_pixels=16)
    onchip = chip.variance(0.0, t, n_pixels=1)
    assert soft == pytest.approx(2 * 16 * (0.002 + nf * 0.0015) + 16 * nf * 0.01)
    assert onchip == pytest.approx(2 * (16 * 0.002 + nf * 0.0015) + nf * 0.01)


def test_a7_one_frame_per_step():
    """frame_policy='per_step' : exactement une image par pas (énoncé A7 :
    SITELLE + EMCCD lit 1 image par pas)."""
    from etc.detector import Detector
    emccd = Detector.emccd
    ins = sfts(detector=emccd("em"), frame_policy="per_step", order=8,
               bandwidth=(6480 * u.AA, 6850 * u.AA))
    obs = ins.observe(scene(1e-17), TEL, 2000 * u.s)
    assert obs.meta["frames"]["frames_per_step"] == 1
    assert obs.meta["frames"]["n_images"] == ins.n_steps


# ======================================================================
# A8. Ciel
# ======================================================================

def _sky(site="paranal", moon="dark"):
    from etc import sky as skies
    return skies.preset(site, moon=moon, crop=(6800 * u.AA, 6900 * u.AA))


def test_a8_oh_lines_resolved():
    """Raies OH traitées raie par raie : grille < 0,05 Å et raie OH
    6865,87 Å (VIDE ; 6863,96 Å dans l'air) bien plus brillante que le
    continu (> 100 x la médiane). Source : ESO SkyCalc (fichier dark.fits).
    NB : le ciel SkyCalc est en longueurs d'onde du vide, les raies
    nébulaires de l'ETC dans l'air (écart de 1,8 Å à Hα, voir A8)."""
    s = _sky()
    lam = s.wavelength.to_value(u.AA)
    assert np.median(np.diff(lam)) < 0.05
    f = s.flux.value
    near = np.abs(lam - 6865.87) < 0.1
    assert f[near].max() > 100 * np.median(f)


def test_a8_moon_parameter():
    """Lune paramétrable (fichiers SkyCalc 'dark' et 'grey') : le ciel gris
    est plus brillant. La masse d'air n'est pas paramétrable (ouvert)."""
    assert _sky(moon="grey").flux.value.sum() > _sky(moon="dark").flux.value.sum()


# ======================================================================
# A9. Multibande
# ======================================================================

def test_a9_masking_and_companions():
    """Scène nulle hors des bandes étroites ; [NII]6548 et [OIII]4959
    présents dans la scène du comparatif v2 (rapports 1/2,95 et 1/2,98).
    Source : énoncé A9."""
    import sys
    niches = Path.home() / "Astro" / "Poste ULaval" / "code_etc" / "niches"   # hors du dépôt depuis le nettoyage
    if not (niches / "compare_niches_v2.py").exists():
        pytest.skip("niches/ absent (~/Astro/Poste ULaval/code_etc/niches)")
    sys.path.insert(0, str(niches))
    import compare_niches_v2 as cv
    n = {"Ha_R": 10, "ratios": {"Ha": 1, "NII": 0.3, "OIII": 0.6}, "v_kms": 300}
    lines = dict(cv.scene_lines(n))
    assert lines[6548.05] == pytest.approx(10 * 0.3 / 2.95)
    assert lines[4958.91] == pytest.approx(10 * 0.6 / 2.98)
    sp = scene(1e-17)
    m = cv.masked(sp, [(6550.0, 6570.0)])
    lam = m.wavelength.to_value(u.AA)
    assert np.all(m.flux.value[(lam < 6550) | (lam > 6570)] == 0)
    assert np.all(m.flux.value[(lam > 6551) & (lam < 6569)] > 0)


# ======================================================================
# A10. Mesure des raies : Fisher vs ajustement conjoint ; [SII]
# ======================================================================

def test_a10_joint_fit_vs_fisher():
    """Raie seule : l'ajustement conjoint (vitesse et largeur libres) donne un
    SNR d'amplitude <= Fisher à profil connu (paramètres en plus). Mesuré :
    0,72 (amplitude corrélée à la largeur, raie de 20 km/s à R = 5000).
    Fournit sigma_v. Source : propriétés de la matrice de Fisher."""
    from etc.snr import joint_line_fit
    ins = sfts(oversample=4, zpd_fraction=0.2)
    lam = 6562.8
    full = scene(1e-17, [(lam, 5e-16, lam * 20 / 299792.458)])
    obs = ins.observe(full, TEL, T)

    def tmpl(l0, v, s):
        return ins.observe(scene(0.0, [(l0 * (1 + v / 299792.458), 5e-16, l0 * s / 299792.458)]),
                           TEL, T).flux.value
    L = tmpl(lam, 0, 20).sum()
    fw = lambda l: ins.fwhm_at(l * u.AA).to_value(u.AA)
    j = joint_line_fit(obs, tmpl, {"Ha": (lam, L)}, fwhm=fw)
    tp = obs._clone(flux=tmpl(lam, 0, 20) * u.electron)
    f = line_snr_fit(obs, [tp], [fw(lam)])
    assert 0.5 * f < j["snr"]["Ha"] <= f * 1.001
    assert 0 < j["sigma_v"] < 50


def test_a10_sii_sum_vs_separate():
    """[SII] : le SNR de la somme est supérieur à celui de chaque raie seule.
    Source : énoncé A10 (deux cas)."""
    ins = sfts(oversample=4, zpd_fraction=0.2)
    comps = [(6716.44, 3e-16), (6730.82, 2.2e-16)]
    s = lambda l: l * 20 / 299792.458
    obs = ins.observe(scene(1e-17, [(l, F, s(l)) for l, F in comps]), TEL, T)
    tps = [obs._clone(flux=ins.observe(scene(0.0, [(l, F, s(l))]), TEL, T).flux)
           for l, F in comps]
    fw = [ins.fwhm_at(l * u.AA) for l, _ in comps]
    tot = line_snr_fit(obs, tps, fw, combine="sum")
    each = line_snr_fit(obs, tps, fw, combine="each")
    assert tot > max(each)


# ======================================================================
# A11. Compétiteurs : validation contre les sensibilités publiées
# ======================================================================

@pytest.mark.xfail(strict=True, reason=(
    "ÉCART A11 : le modèle LVM (25 %, 3 e- x √12 par bin, ciel sombre de "
    "Paranal) donne SNR = 3,3 au lieu de 5 pour 6e-18 erg/s/cm²/arcsec² en "
    "900 s : LVM ~2,2 fois trop lent dans le comparatif."))
def test_a11_lvm_published_depth():
    """LVM : 5σ = 6e-18 erg/s/cm²/arcsec² en Hα en 900 s par fibre de 35,3″
    (Drory et al. 2024, arXiv:2405.01637, sec. V.1 et table 1 ; valeur lue
    dans un résumé de la section, à confirmer). Tolérance 20 %."""
    import sys
    niches = Path.home() / "Astro" / "Poste ULaval" / "code_etc" / "niches"   # hors du dépôt depuis le nettoyage
    if not (niches / "compare_niches_v2.py").exists():
        pytest.skip("niches/ absent (~/Astro/Poste ULaval/code_etc/niches)")
    sys.path.insert(0, str(niches))
    import compare_niches_v2 as cv
    from etc import sky as skies
    from etc.spectrograph import Spectrograph
    from etc.common import crop_to_bandwidth
    sky = skies.preset("paranal", crop=(6400 * u.AA, 6700 * u.AA))
    R = (6e-18 * cv.SB / cv.rayleigh_to_sb(1.0, 6562.8)).decompose().value
    sc = cv.Scene({"Ha_R": R, "ratios": {"Ha": 1.0}, "v_kms": 300}, sky)
    spec = cv.resolve("lvm")
    tel = Telescope(collecting_area=spec["area_m2"] * u.m**2)
    det = Detector(bias_noise=spec["read_noise_per_bin"] * u.electron,
                   dark_current=0.002 * u.electron / u.s, frame_time=900 * u.s)
    band = (6482.8 * u.AA, 6642.8 * u.AA)
    ins = Spectrograph(throughput=spec["transmission"], R_halpha=4000, bandwidth=band,
                       pixel_size=np.sqrt(np.pi) / 2 * 35.3 * u.arcsec, detector=det)
    obs = ins.observe(crop_to_bandwidth(sc.full, band), tel, 900 * u.s)
    sky_e = ins.observe(crop_to_bandwidth(sc.sky, band), tel, 900 * u.s).flux.value
    obs.meta["noise"] = np.sqrt(obs.meta["noise"].value ** 2 + sky_e / 59) * u.electron
    tp = ins.observe(crop_to_bandwidth(sc.comp[6562.8], band), tel, 900 * u.s)
    assert line_snr_fit(obs, [tp], [ins.fwhm_at(6562.8 * u.AA)]) == pytest.approx(5.0, rel=0.2)


@pytest.mark.skip(reason=(
    "A11 Dragonfly : la limite ~1e-20 erg/s/cm²/arcsec² de Chen et al. 2024 "
    "(arXiv:2406.15101, sec. 1) n'a ni niveau de SNR, ni échelle spatiale, ni "
    "temps de pose : non testable."))
def test_a11_dragonfly_published_limit():
    pass


# ======================================================================
# B. Améliorations
# ======================================================================

def test_b3_sitelle_imposed_step():
    """B3 : pas imposé (2943 nm x cos 15,35°, ordre 8) ; SN3 sans repliement ;
    R = 3500 en Hα, ZPD 20 % -> 612 pas. Tolérance : exact.
    Source : décision du 2026-11-27, ORB config.sitelle.orb."""
    import warnings
    step = 2943 * np.cos(np.deg2rad(15.35)) * u.nm
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        ins = sfts(R_halpha=3500, order=8, step=step, zpd_fraction=0.2,
                   bandwidth=(6470 * u.AA, 6850 * u.AA), overhead_per_step=3.5 * u.s)
        assert ins.n_steps == 612
    assert ins.cube_overheads().to_value(u.s) == pytest.approx(612 * 3.5)


def test_b4_optimal_frame_time():
    """B4 : cadence minimale qui respecte l'échantillonnage et <= 0,1
    e-/pixel/image en comptage de photons."""
    from etc.fts import optimal_frame_time
    assert optimal_frame_time(0.01, 5.0, True) == (5.0, True)           # 0,05 e-/image
    ft, ok = optimal_frame_time(1.0, 5.0, True)
    assert ft == pytest.approx(0.1) and ok                               # 0,1 e-/image
    ft, ok = optimal_frame_time(10.0, 5.0, True)
    assert ft == pytest.approx(1 / 16.7) and not ok                      # saturé
    assert optimal_frame_time(10.0, 5.0, False) == (5.0, True)           # amplifié


def test_b5_sky_presets():
    """B5 : OMM = Paranal + 1 mag/arcsec² (x 2,512), signalé comme hypothèse."""
    from etc import sky as skies
    a, b = _sky("paranal"), _sky("omm")
    assert b.flux.value.sum() / a.flux.value.sum() == pytest.approx(10**0.4, rel=1e-6)
    assert "hypothèse" in b.meta["hypothese_ciel"]


def test_b6_one_output():
    """B6 : une sortie = moitié du flux ; SNR photonique x 1/√2.
    Tolérance 1 %."""
    s2, *_ = unresolved_line_snr(sfts(cameras=2))
    s1, *_ = unresolved_line_snr(sfts(cameras=1))
    assert s1 / s2 == pytest.approx(1 / np.sqrt(2), rel=0.01)


def test_b7_modulation_curve():
    """B7 : EM(λ) en vecteur ; le signal d'une raie est multiplié par EM(λ),
    le bruit (niveau DC) inchangé. Tolérance 1 %."""
    s1, *_ = unresolved_line_snr(sfts(oversample=4))
    s2, *_ = unresolved_line_snr(sfts(oversample=4, me_curve=([600, 700], [0.6, 0.8])))
    me = np.interp(656.28, [600, 700], [0.6, 0.8])
    assert s2 / s1 == pytest.approx(me, rel=0.01)


def test_b8_detector_library():
    """B8 : bibliothèque (CCD, EMCCD amplifié / comptage, qCMOS)."""
    from etc.detector import Detector
    assert Detector.ccd().bias_noise.value == 3.5
    assert Detector.emccd("pc").photon_counting
    assert not Detector.emccd("em").photon_counting
    q = Detector.qcmos()
    assert q.emccd_gain is None and q.cic == 0 and q.bias_noise.value == pytest.approx(0.27)


def test_a8_airglow_component_names():
    """etc/sky.py : 'airglow_lines' = colonne SkyCalc flux_ael (raies, très
    piquée : pic > 1000 x médiane entre 6500 et 6900 Å) ; 'airglow_continuum'
    = flux_arc (lisse : pic < 2 x médiane). Noms inversés avant le
    2026-11-28. Source : documentation ESO SkyCalc."""
    import contextlib, io, warnings
    from etc.sky import SkySpectrum
    with contextlib.redirect_stdout(io.StringIO()), warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = SkySpectrum.dark()
    lam = s.wavelength.to_value(u.AA)
    m = (lam > 6500) & (lam < 6900)
    lines = s.components["airglow_lines"].value[m]
    cont = s.components["airglow_continuum"].value[m]
    assert lines.max() > 1000 * np.median(lines)
    assert cont.max() < 2 * np.median(cont)


# ======================================================================
# Balayage continu (THÉSÉE / iFTS compact)
# ======================================================================

def cfts(**kw):
    base = dict(throughput=0.35, R_halpha=2000, pixel_size=1 * u.arcsec, detector=Detector(),
                bandwidth=(362.6 * np.cos(np.deg2rad(8)) * u.nm, 685 * u.nm),
                order=0, zpd_fraction=0.2, scan_mode="continuous")
    base.update(kw)
    return Interferometer(**base)


def test_constant_fwhm_sinc():
    """FWHM_SINC_COEFF = 1,20671 (orb.constants)."""
    from etc.constants import FWHM_SINC_COEFF as C
    assert C == 1.20671 and FWHM_SINC_COEFF == C


def test_continuous_scan_params_notebook():
    """continuous_scan_params = sortie de compute_spice_observation_params
    (THÉSÉE/simulation.ipynb, SN123, 3 h, R = 2000, x2)."""
    from etc.fts import continuous_scan_params
    p = continuous_scan_params(362.6, 3 * 3600, 2000, 2)
    assert (p.step_nb_right, p.zpd_index, p.step_nb, p.nyquist_step_nb) == (8822, 2205, 11027, 5513)
    assert p.step_nm == pytest.approx(90.65)
    assert round(p.resolution["Halpha"]) == 2000 and round(p.resolution["OIII"]) == 2621
    assert p.passes[1][0] == pytest.approx(10800 / 11027)


def test_continuous_interferometer_sampling():
    """Interferometer(scan_mode='continuous') : mêmes nombres de pas que le
    notebook (bande décalée de cos 8° : l'ETC travaille en pas effectifs)."""
    ins = cfts()
    order, step, n, zpd = ins.sampling
    assert (order, n, zpd) == (0, 11027, 2205)
    assert step.to_value(u.nm) == pytest.approx(90.65 * np.cos(np.deg2rad(8)), rel=1e-9)
    assert ins.oversampling == 2
    r = ins.scan_report(3 * u.hour)
    assert r.step_nb == 11027 and r.nyquist_step_nb == 5513
    assert r.resolution["Halpha"] == pytest.approx(2000, rel=2e-4)  # dernier pas réel


def test_continuous_boxcar_matches_bruteforce():
    """Chaque échantillon = moyenne de l'interférogramme sur un pas (comme
    binned_mean du notebook) : comparaison à une intégration numérique d'un
    cosinus pur. Tolérance 1e-3 de l'amplitude."""
    from etc.interferogram import Interferogram
    n, zpd = 64, 8
    sig0 = 24 * (2 * 26000.0) / n          # centre du bin 24 de la FFT (Nyquist réel 52000)
    nyq_step = 1 / (2 * 26000.0) * u.cm
    grid = np.linspace(15000, 26000, 200001) * u.cm**-1
    dens = np.exp(-0.5 * ((grid.value - sig0) / 0.5) ** 2)
    sp = Spectrum(wavelength=grid, flux=dens * u.electron * u.cm, native_fwhm=None)
    a = Interferogram.from_spectrum(sp, nyq_step, n, zpd, 0, scan_mode="continuous", oversampling=2)
    d = a.opd_step.to_value(u.cm)
    x = (np.arange(n) - zpd) * d
    tot = dens.sum() * (grid[1] - grid[0]).value
    sub = np.linspace(-0.5, 0.5, 2001)
    ref = np.array([np.mean(np.cos(2 * np.pi * sig0 * (xi + sub * d))) for xi in x])
    mod = (a.signal.value - tot / n) / (tot / n)
    assert np.max(np.abs(mod - ref)) < 1e-3
    assert np.max(np.abs(mod)) == pytest.approx(np.sinc(sig0 * d), rel=1e-3)


def test_scan_mode_validation():
    with pytest.raises(ValueError):
        cfts(order=8)
    with pytest.raises(ValueError):
        cfts(order=None)
    with pytest.raises(ValueError):
        fts(scan_oversampling=2)
    assert fts(scan_oversampling=1).oversampling == 1


def test_continuous_loses_modulation_vs_step_scan():
    """À même échantillonnage, le continu perd sinc(σΔ) sur la raie
    (x2 : 0,90 à Hα pour Δ = λ_min/4)."""
    ins_c = cfts()
    _, step, n, zpd = ins_c.sampling
    from etc.interferogram import Interferogram
    grid = np.linspace(14000, 28000, 140001) * u.cm**-1
    s0 = SIGMA_HA
    dens = np.exp(-0.5 * ((grid.value - s0) / 0.3) ** 2)
    sp = Spectrum(wavelength=grid, flux=dens * u.electron * u.cm, native_fwhm=None)
    ic = Interferogram.from_spectrum(sp, step * 2, n, zpd, 0, scan_mode="continuous")
    i_s = Interferogram.from_spectrum(sp, step, n, zpd, 0)
    pc = np.max(np.abs(ic.get_spectrum().flux.value))
    ps = np.max(np.abs(i_s.get_spectrum().flux.value))
    assert pc / ps == pytest.approx(np.sinc(s0 * step.to_value(u.cm)), rel=2e-3)


# ======================================================================
# v5 : EMCCD trame par trame, éphémérides
# ======================================================================

def test_pc_efficiency_controls():
    """Efficacité du comptage η² x / (e^m - 1), m = η x + CIC (+ D t) :
    0,74 ± 0,01 à x = 0,01 et 0,85 ± 0,01 à x = 0,04 (demande v5)."""
    from etc.detector import pc_efficiency
    assert pc_efficiency(0.01, 0.91, 0.002, 0.0004 / 16.7) == pytest.approx(0.74, abs=0.01)
    assert pc_efficiency(0.04, 0.91, 0.002, 0.0004 / 16.7) == pytest.approx(0.85, abs=0.01)


def test_framed_emccd_variance():
    """FramedEMCCD : trames non entières, fond non multiplié par η,
    pixels natifs par pixel de calcul."""
    from etc.detector import FramedEMCCD
    d = FramedEMCCD.hnu1024("pc", fps=10.0, cic=0.002, dark=0.0004, pixels_per_element=2.0)
    T, x = 0.35, 0.05                     # 3,5 trames ; x photo-e/pixel/trame
    N = 2.0 * 3.5
    mu = 0.91 * x * N
    m = 0.91 * x + 0.002 + 0.0004 / 10
    assert d.n_frames(T * u.s) == pytest.approx(3.5)
    assert d.variance(mu, T * u.s) == pytest.approx(N * np.expm1(m), rel=1e-12)


def test_ephemeris_omm():
    """Virgo (Déc. +13°) culmine à ~58° à l'OMM ; W4/W5 (Déc. +61°) reste
    au-dessus de 30° toute la nuit en hiver ; Cygnus Loop observable en été."""
    from astropy.coordinates import SkyCoord
    from etc.ephemeris import Ephemeris, Site
    eph = Ephemeris(Site.omm(), year=2031, step=30 * u.min)
    virgo = eph.visibility(SkyCoord("12h36m50s +13d10m"), 30 * u.deg)
    alt_max = np.degrees(np.arcsin(1 / virgo.min_airmass()))
    assert alt_max == pytest.approx(90 - 45.455 + 13.17, abs=1.0)
    w45 = eph.visibility(SkyCoord("2h45m +61d00m"), 30 * u.deg)
    assert w45.t_vis_max()[0].value > 11
    cyg = eph.visibility(SkyCoord("20h51m +30d40m"), 30 * u.deg)
    assert {7, 8} <= set(cyg.season(2 * u.h)) and 1 not in cyg.season(2 * u.h)
