"""
Courbes de transmission de SITELLE, lues dans ORB (orb/data, voir etc.orb_data) : mêmes fichiers
et même modèle que orb.photometry.Photometry (test_orb_data vérifie l'accord).

Modèle d'ORB (orb/photometry.py, Martin et al. 2021, éq. 12-15) :
    t(λ)  = t_atm(λ, masse d'air) · R_miroir(λ)² · t_optique,filtre(λ)
            · t_filtre(λ) · QE(λ)              (les DEUX caméras : QE moyen)
    ME(λ) = 4RT(λ) · ME_jitter(λ)² · ME_front d'onde(λ)
    ME_jitter = 1 - 2 π² δ² σ²      (δ = jitter OPD, OPD_JITTER de config.sitelle.orb)
    ME_fo     = 1 - 2 π² Δ² σ²      (erreur de front d'onde WF_ERROR de config.sitelle.orb)
t s'applique à tout le flux (bruit), ME seulement au signal modulé.
"""

import numpy as np
import astropy.units as u

from . import orb_data

INSTRUMENT = "sitelle"
FILTERS = ("SN1", "SN2", "SN3", "C1", "C2", "C3", "C4")

# Noms des courbes (anciens csv de l'ETC) -> fichiers d'ORB ("orb:CLÉ" : clé de config.sitelle.orb)
CURVES = {
    "4RT": "orb:4RT_FILE",
    "atm_ext_MAUNA_KEA": "orb:ATM_EXTINCTION_FILE",
    "mirror_CFHT": "orb:MIR_TRANSMISSION_FILE",
    "QE_cam1": "orb:CAM1_QE_FILE",
    "QE_cam2": "orb:CAM2_QE_FILE",
}


def _spec(name):
    if name in CURVES:
        return CURVES[name]
    kind, _, filt = name.partition("_")
    if kind == "filter":
        return "orb:" + orb_data.filter_info(filt)["path"].rsplit("/", 1)[-1]
    if kind == "optics":
        return f"orb:optics_{filt}.hdf5"
    raise ValueError(f"courbe SITELLE inconnue {name!r}")


def load_curve(name):
    """(lambda_nm, valeur) d'une courbe de SITELLE (fichier d'ORB)."""
    file_name, _ = orb_data.resolve(_spec(name), INSTRUMENT)
    return orb_data.load_curve(file_name)


def curve(name, wavelength):
    """Courbe interpolée sur `wavelength` (Quantity), 0 hors domaine."""
    return orb_data.curve(_spec(name), wavelength, INSTRUMENT, outside=0.0)


def config_opd_jitter_nm():
    return orb_data.config_value(INSTRUMENT, "OPD_JITTER", float)


def config_wf_error():
    return orb_data.config_value(INSTRUMENT, "WF_ERROR", float)


def modulation_efficiency(wavelength, opd_jitter_nm=None, wf_error=None):
    """ME(λ) de SITELLE : 4RT × ME_jitter² × ME_front d'onde (fonctions d'orb.utils.photometry,
    comme orb.photometry.Photometry.get_modulation_efficiency)."""
    import orb.utils.photometry as oup
    jitter = config_opd_jitter_nm() if opd_jitter_nm is None else opd_jitter_nm
    wfe = config_wf_error() if wf_error is None else wf_error
    sigma = 1e7 / u.Quantity(wavelength).to_value(u.nm)            # cm-1
    me_j = oup.modulation_efficiency_opd_jitter(sigma, jitter)
    me_wf = oup.modulation_efficiency_wavefront_error(sigma, wfe)
    return curve("4RT", wavelength) * me_j**2 * me_wf


def atmosphere(wavelength, airmass=1.0):
    """Transmission atmosphérique (ATM_EXTINCTION_FILE de config.sitelle.orb : Mauna Kea)."""
    import orb.utils.photometry as oup
    return oup.ext2trans(curve("atm_ext_MAUNA_KEA", wavelength), airmass)


def transmission(filter_name, wavelength, airmass=1.0, cameras=2,
                 include_atmosphere=True, include_telescope=True,
                 plot=False, include_me=False, ax=None):
    """Transmission non modulée t(λ) (sans ME), deux caméras par défaut.

    cameras=1 : une seule caméra (moitié du flux, comme ORB camera_index != 0).
    include_atmosphere, include_telescope : inclure l'atmosphère (Mauna Kea,
        masse d'air `airmass`) et les deux miroirs du CFHT (R²).
    plot=True : trace chaque courbe utilisée et la courbe finale (seulement
        les termes retenus par include_atmosphere / include_telescope), et
        renvoie un dict {nom: tableau} avec la clé "total" (= t). Avec
        include_me=True, ajoute l'EM et le produit t × EM (tracé en
        pointillé). ax : axe matplotlib existant (sinon une nouvelle figure).
    """
    if filter_name not in FILTERS:
        raise ValueError(f"filtre inconnu {filter_name}")
    terms = {
        f"optique ({filter_name})": curve(f"optics_{filter_name}", wavelength),
        f"filtre {filter_name}": curve(f"filter_{filter_name}", wavelength),
        "QE (moyenne des 2 caméras)": 0.5 * (curve("QE_cam1", wavelength) + curve("QE_cam2", wavelength)),
    }
    if include_telescope:
        terms["télescope CFHT (R²)"] = curve("mirror_CFHT", wavelength) ** 2
    if include_atmosphere:
        terms[f"atmosphère (X = {airmass:g})"] = atmosphere(wavelength, airmass)
    t = np.prod(np.array(list(terms.values())), axis=0)
    if cameras == 1:
        terms["une caméra (× 0,5)"] = np.full(np.shape(t), 0.5)
        t = t / 2
    if not plot:
        return t

    out = dict(terms)
    out["total"] = t
    if include_me:
        out["EM (modulation)"] = modulation_efficiency(wavelength)
        out["total × EM"] = t * out["EM (modulation)"]
    import matplotlib.pyplot as plt
    if ax is None:
        _, ax = plt.subplots(figsize=(8, 4.5))
    lam = u.Quantity(wavelength).to_value(u.nm)
    for name, y in out.items():
        if name == "total":
            ax.plot(lam, y, color="k", lw=2.2, label=f"total (max {np.max(y):.3f})")
        elif name == "total × EM":
            ax.plot(lam, y, color="k", lw=2.0, ls="--", label=f"total × EM (max {np.max(y):.3f})")
        else:
            ax.plot(lam, y, lw=1.2, label=name)
    ax.set_xlabel("λ (nm)")
    ax.set_ylabel("transmission")
    ax.set_ylim(0, 1.05)
    ax.set_title(f"SITELLE {filter_name} : courbes de transmission"
                 + ("" if cameras == 2 else " (une caméra)"))
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8, loc="lower center", ncol=2)
    return out


def apply_transmission(spectrum, t):
    """Spectre (Spectrum de l'ETC) multiplié par une transmission t(λ)
    (tableau sur sa grille). À utiliser avec throughput=1 dans
    Interferometer / Spectrograph."""
    return spectrum._clone(flux=spectrum.flux * t)


def mean_terms(filter_name, airmass=1.0, threshold=0.5):
    """Moyennes de chaque terme dans la bande passante du filtre
    (points où t_filtre > threshold x max), pour comparer à la table 2 de
    Martin et al. (2021). NB : le « t » de cette table vaut t x ME."""
    x, y = load_curve(f"filter_{filter_name}")
    lam = x[y > threshold * y.max()] * u.nm
    terms = {
        "t_atm": atmosphere(lam, airmass),
        "t_tel": curve("mirror_CFHT", lam) ** 2,
        "t_opt": curve(f"optics_{filter_name}", lam),
        "t_filter": curve(f"filter_{filter_name}", lam),
        "QE": 0.5 * (curve("QE_cam1", lam) + curve("QE_cam2", lam)),
        "ME": modulation_efficiency(lam),
        "t": transmission(filter_name, lam, airmass),
        "t_x_ME": transmission(filter_name, lam, airmass) * modulation_efficiency(lam),
    }
    return {k: float(np.mean(v)) for k, v in terms.items()}
