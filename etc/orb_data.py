"""
Données instrumentales lues dans ORB (orb/data) : la seule source de vérité.

ORB (github.com/thomasorb/orb) est le cœur logiciel commun à ORBS, ORCS, Oort et l'ETC. L'ETC
ne garde aucune copie des données d'instrument : surfaces collectrices, courbes de transmission,
filtres, efficacités quantiques, extinction et caméras sont lus ici, dans les fichiers d'ORB.

- config(instrument)         : configuration d'instrument d'ORB (orb/data/config.<instrument>.orb)
- collecting_area(instrument): MIR_SURFACE (cm²) en m²
- curve(spec, λ)             : courbe d'ORB (hdf5, axe en cm⁻¹) interpolée sur λ
- resolve(spec, instrument)  : nom de fichier d'une spécification « orb:… » (voir curve)
- filter_info(nom)           : fichier, bande, ordre et pas d'un filtre d'ORB
- camera(nom)                : fichier caméra (orb/data/camera.<nom>.txt), partagé avec Oort

Spécification d'une courbe (YAML de Simulation, instrument.curves / me_curves) :
    orb:FICHIER.hdf5          un fichier d'orb/data (ex. orb:SPIOMM.optics.hdf5)
    orb:CLÉ                   le fichier nommé par la clé CLÉ de la configuration d'instrument
                              (ex. orb:OPTICS_FILE, orb:CAM1_QE_FILE, orb:4RT_FILE)
    …^n                       puissance n (ex. orb:MIR_TRANSMISSION_FILE^2 : deux miroirs)
"""

from __future__ import annotations

import os
from functools import lru_cache

import numpy as np
import astropy.units as u

PREFIX = "orb:"


def _orb_core():
    try:
        import orb.core
    except ImportError as exc:  # pragma: no cover
        raise ImportError("ORB est requis : l'ETC lit les données d'instrument dans ORB "
                          "(github.com/thomasorb/orb ; sur lucie : conda activate orb3)") from exc
    return orb.core


def data_path(file_name):
    """Chemin d'un fichier de données d'ORB (orb/data, ou un fichier qui le remplace)."""
    path = _orb_core().Tools()._get_orb_data_file_path(file_name)
    if not os.path.exists(path):
        raise FileNotFoundError(f"fichier de données d'ORB introuvable : {file_name} ({path})")
    return path


def _read_kv(path, first_word=True):
    """Fichier « CLÉ valeur # commentaire ». first_word : premier mot seulement (lecture d'ORB)."""
    out = {}
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.split("#")[0].strip()
            if not line or not line.split()[0].isupper():
                continue
            items = line.split(None, 1)
            if len(items) == 2:
                out[items[0]] = items[1].split()[0] if first_word else items[1].strip()
    return out


@lru_cache(maxsize=None)
def config(instrument):
    """{CLÉ: valeur (str)} de orb/data/config.<instrument>.orb, lu comme ORB (premier mot).
    Contient aussi les clés qu'ORB ne charge pas (OPTICS_FILE, OPTICS_PORTS…)."""
    tools = _orb_core().Tools(instrument=instrument)      # valide l'instrument
    return dict(_read_kv(tools._get_config_file_path()))


def config_value(instrument, key, cast=str):
    cfg = config(instrument)
    if key not in cfg:
        raise KeyError(f"clé {key} absente de config.{instrument}.orb (ORB)")
    return cast(cfg[key])


def collecting_area(instrument):
    """Surface collectrice (MIR_SURFACE d'ORB, cm²), en m²."""
    return (config_value(instrument, "MIR_SURFACE", float) * u.cm**2).to(u.m**2)


def resolve(spec, instrument=None):
    """(nom de fichier d'ORB, puissance) d'une spécification « orb:… »."""
    s = str(spec)
    if s.startswith(PREFIX):
        s = s[len(PREFIX):]
    power = 1.0
    if "^" in s:
        s, p = s.rsplit("^", 1)
        power = float(p)
    if s.isupper() and "." not in s:
        if instrument is None:
            raise ValueError(f"{spec} : clé de configuration sans instrument ORB (clé `orb` du YAML)")
        s = config_value(instrument, s)
    return s, power


@lru_cache(maxsize=None)
def load_curve(file_name):
    """(λ nm croissant, valeur) d'une courbe d'ORB (hdf5 : axe en cm⁻¹, données 'data' ou 'vector')."""
    vec = _orb_core().Vector1d(data_path(file_name))
    sigma = np.asarray(vec.axis.data, float)
    val = np.asarray(vec.data, float)
    ok = sigma > 0
    lam = 1e7 / sigma[ok]
    order = np.argsort(lam)
    return lam[order], val[ok][order]


def curve(spec, wavelength, instrument=None, outside="edge"):
    """Courbe d'ORB interpolée sur `wavelength` (Quantity, ou nombres en nm).

    outside : 'edge' (valeur du bord, comme les csv de l'ETC) ou un nombre (ex. 0.0)."""
    name, power = resolve(spec, instrument)
    lam = (u.Quantity(wavelength).to_value(u.nm) if isinstance(wavelength, u.Quantity)
           else np.asarray(wavelength, float))
    x, y = load_curve(name)
    if outside == "edge":
        t = np.interp(lam, x, y)
    else:
        t = np.interp(lam, x, y, left=float(outside), right=float(outside))
    return t if power == 1.0 else t ** power


def extinction(file_name, wavelength):
    """k(λ) en mag/masse d'air (fichier d'extinction d'ORB, ex. MEGANTIC.atm_ext.hdf5)."""
    return curve(file_name, wavelength)


@lru_cache(maxsize=None)
def filter_info(name):
    """Filtre d'ORB : dict(path, band_nm (min, max), order, step_nm, modulation_efficiency)."""
    ff = _orb_core().FilterFile(name)
    p = ff.params
    return dict(path=ff.basic_path, band_nm=(float(p.bandpass_min_nm), float(p.bandpass_max_nm)),
                order=int(p.order), step_nm=float(p.step),
                modulation_efficiency=float(p.modulation_efficiency))


def has_filter(name):
    try:
        return os.path.exists(_orb_core().Tools()._get_filter_file_path(str(name)))
    except Exception:
        return False


@lru_cache(maxsize=None)
def camera(name):
    """Fichier caméra d'ORB (orb/data/camera.<nom>.txt, partagé avec Oort) : {CLÉ: valeur (str)}.
    Les valeurs par modèle de refroidissement (MODELS a,b,c ; DARK x,y,z…) restent des chaînes :
    voir camera_value."""
    return dict(_read_kv(data_path(f"camera.{name}.txt"), first_word=False))


def camera_value(name, key, model=None, cast=float):
    """Valeur KEY du fichier caméra ; pour une valeur par modèle (« a,b,c »), celle de `model`."""
    cam = camera(name)
    if key not in cam:
        raise KeyError(f"clé {key} absente de camera.{name}.txt (ORB)")
    values = [v.strip() for v in cam[key].split(",")]
    if len(values) == 1:
        return cast(values[0])
    models = [m.strip().lower() for m in cam.get("MODELS", "").split(",")]
    if model is None or str(model).lower() not in models:
        raise ValueError(f"camera.{name}.txt : {key} dépend du modèle ({', '.join(models)}), "
                         f"modèle donné : {model!r}")
    return cast(values[models.index(str(model).lower())])
