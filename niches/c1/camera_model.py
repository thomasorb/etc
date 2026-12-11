"""Modèle de super-pixel pour les caméras de THÉSÉE (sans dépendance à l'ETC).

Un super-pixel de n x n pixels natifs :
  - CCD, EMCCD : charges additionnées sur la puce, une seule lecture
    (bruit de lecture payé une fois ; CIC série payé une fois) ;
  - CMOS : somme numérique (bruit de lecture payé n² fois, en variance).
Obscurité : toujours x n². CIC parallèle : x n² (créée pendant les transferts verticaux).
"""
from dataclasses import dataclass
from pathlib import Path
import numpy as np

PLATE_SCALE = 27.7          # ″/mm au plan focal de THÉSÉE (12′ sur 26 mm)
FIELD_MAX = 12.0            # ′, champ corrigé (hypothèse : celui de SpIOMM)
EMCCD_OUT_NOISE = 0.1 * 5000  # e- de sortie (convention de Detector.hnu1024)


def load_catalog(path=None):
    import yaml
    path = Path(path) if path else Path(__file__).with_name("cameras_thesee.yaml")
    with open(path) as fh:
        return yaml.safe_load(fh)


def pixel_arcsec(cam):
    return cam["px_um"] * 1e-3 * PLATE_SCALE


def field_arcmin(cam):
    """Côtés du champ (′), bornés par le champ corrigé, et côté du carré de même surface."""
    fx = min(cam["nx"] * cam["px_um"] * 1e-3 * PLATE_SCALE / 60, FIELD_MAX)
    fy = min(cam["ny"] * cam["px_um"] * 1e-3 * PLATE_SCALE / 60, FIELD_MAX)
    return fx, fy, float(np.sqrt(fx * fy))


def qe_at(cam, lam_nm):
    q = np.array(cam["qe"], float)
    return np.interp(lam_nm, q[:, 0], q[:, 1])


@dataclass
class SuperPixel:
    mode: str          # "pc", "em" (EMCCD) ou "conv" (CCD, CMOS, canal conventionnel)
    n: int             # binning n x n
    rn: float          # bruit de lecture par super-pixel (e-), entrée référée
    dark: float        # e-/super-pixel/s
    cic: float         # e-/super-pixel/trame
    t_read: float      # s, lecture d'une trame binnée
    fps_max: float     # im/s
    speed: str         # libellé de la vitesse de lecture

    @property
    def label(self):
        return f"{self.mode} {self.n}x{self.n} {self.speed}".strip()


def superpixel(cam, mode, n, speed=None, cic_par_frac=0.5):
    """Paramètres d'un super-pixel n x n pour une caméra, un mode et une vitesse."""
    n2 = n * n
    nx, ny = cam["nx"], cam["ny"]
    dark = cam["dark"] * n2
    kind = cam["kind"]
    if mode in ("pc", "em"):
        if kind != "emccd":
            raise ValueError("comptage et EM réservés aux EMCCD")
        e = cam["em"]
        t_read = ny * e["t_vshift_s"] + nx * ny / n2 / e["pixel_rate_hz"]
        cic = cam["cic"] * (cic_par_frac * n2 + (1 - cic_par_frac))
        # plein cadre : la cadence de la fiche ; binné : limitée par la lecture
        fps = e["fps_cap"] if n == 1 else min(e["fps_cap"] * n2, 1 / t_read)
        return SuperPixel(mode, n, EMCCD_OUT_NOISE, dark, cic, t_read, fps, "EM")
    if mode != "conv":
        raise ValueError(mode)
    if kind == "cmos":
        c = cam["cmos"]
        return SuperPixel(mode, n, c["rn_e"] * n, dark, 0.0, c["t_read_full_s"],
                          1 / c["t_read_full_s"], "")
    sp = speed if speed is not None else cam["conv"]["speeds"][0]
    c = cam["conv"]
    t_read = ny * c["t_vshift_s"] + nx * ny / n2 / sp["rate_hz"]
    rn = sp["rn_e"] if cam["onchip_bin"] else sp["rn_e"] * n
    return SuperPixel(mode, n, rn, dark, 0.0, t_read, 1 / t_read, f"{sp['rate_hz'] / 1e6:g} MHz")


def configurations(cam, bins=(1, 2, 3, 4), cic_par_frac=0.5):
    """Toutes les configurations (mode de balayage, super-pixel) qu'une caméra permet."""
    out = []
    if cam["kind"] == "emccd":
        for n in (1, 2):
            out.append(("cont", superpixel(cam, "pc", n, cic_par_frac=cic_par_frac)))
        for n in bins:
            out.append(("cont", superpixel(cam, "em", n, cic_par_frac=cic_par_frac)))
    speeds = cam["conv"]["speeds"] if cam["kind"] in ("ccd", "emccd") else [None]
    nlist = bins if (cam["kind"] != "cmos") else bins + (5, 6, 8, 10, 12, 14)
    for sp in speeds:
        for n in nlist:
            s = superpixel(cam, "conv", n, sp)
            out.append(("cont", s))
            out.append(("step", s))
    return out


def efficiency_conv(signal_e, sp):
    """Efficacité (signal²/variance relatif au bruit de photons seul) d'une trame conventionnelle."""
    return signal_e / (signal_e + sp.rn ** 2)


def pc_efficiency(x, sp, eta=0.91):
    """Efficacité du comptage pour x photo-e-/super-pixel/trame (inversion du comptage binaire)."""
    m = eta * x + sp.cic
    return eta ** 2 * x / np.expm1(m)
