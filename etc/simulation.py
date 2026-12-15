"""
Simulation : point d'entrée unique de l'ETC.

    from etc.simulation import Simulation

    sim = Simulation("thesee")                        # préréglage (etc/data/simulation/thesee.yaml)
    sim = Simulation("mon_cas.yaml", exposure_h=5)    # fichier d'entrée + surcharges
    sim = Simulation("sitelle", filter="SN2", target="planetary_nebula", oiii=5e-16)

    spec = sim.run()          # spectre « réel » (bruité), Spectrum de l'ETC, en e- par bin
    sim.snr                   # SNR attendu (Fisher) de chaque raie
    sim.plot()                # interférogramme et spectre, avec et sans bruit
    fit = sim.fit_orb()       # fit ORB (sinc) du spectre bruité ; spec.convert_to_orb() pour ORB/ORCS

Le fichier d'entrée (YAML) a sept sections : telescope, sky, target, instrument, mode, detector,
observation. Un préréglage peut en hériter d'un autre (clé `base`). Les kwargs du constructeur
surchargent le fichier à la volée :
  - un nom de clé seul, s'il n'existe que dans une section : exposure_h=5, R=5000, scan="step" ;
  - « section.clé » ou « section__clé » si le nom est ambigu : detector__dark=0.002 ;
  - une section entière par un dict (fusionné) : sky={"airmass": 1.5} ;
  - quelques raccourcis : target="planetary_nebula", detector="pc", sky="omm_reference".
Unités implicites (nombres simples) : heures, nm, arcsec, m², erg/s/cm²/arcsec², km/s, e-, e-/s.
Une Quantity astropy est aussi acceptée et convertie.
"""

from __future__ import annotations

import copy
import dataclasses
import warnings
from pathlib import Path

import numpy as np
import astropy.units as u

from .common import crop_to_bandwidth
from .detector import Detector
from .emission import EmissionLineSpectrum
from .fts import ScanningInterferometer, r_halpha_for
from .spectrograph import Spectrograph
from . import sky as sky_presets
from .snr import line_snr_fit
from .spectrum import Spectrum
from .telescope import Telescope
from . import sitelle
from . import orb_data

PRESETS = Path(__file__).parent / "data" / "simulation"
SB_UNIT = u.erg / u.s / u.cm**2 / u.arcsec**2
from .sky import SPLIT_NM           # frontière rouge / bleu (ciel, extinction)

# Raies (nom ORB, λ au repos en Å) et rapports au flux de référence de chaque type de cible
# (mêmes valeurs que etc.emission).
LINES = {"Hbeta": 4861.33, "[OIII]4959": 4958.91, "[OIII]5007": 5006.84, "[OI]6300": 6300.30,
         "[NII]6548": 6548.05, "Halpha": 6562.80, "[NII]6583": 6583.45,
         "[SII]6717": 6716.44, "[SII]6731": 6730.82}
TARGETS = {
    "hii_region": dict(ref="halpha", sigma_kms=20, ratios={
        "Hbeta": 1 / 2.86, "[OIII]4959": 1 / 2.86, "[OIII]5007": 3 / 2.86, "[OI]6300": 0.10 / 2.86,
        "[NII]6548": 0.30 / 2.86, "Halpha": 1.0, "[NII]6583": 0.90 / 2.86,
        "[SII]6717": 0.40 / 2.86, "[SII]6731": 0.35 / 2.86}),
    "planetary_nebula": dict(ref="oiii", sigma_kms=10, ratios={
        "Hbeta": 1 / 10, "[OIII]4959": 1 / 3, "[OIII]5007": 1.0, "Halpha": 1 / 4}),
    "agn_nlr": dict(ref="oiii", sigma_kms=150, ratios={
        "Hbeta": 1 / 5, "[OIII]4959": 1 / 3, "[OIII]5007": 1.0, "[NII]6548": 1 / 8,
        "Halpha": 1 / 3, "[NII]6583": 1 / 4}),
    "supernova_remnant": dict(ref="halpha", sigma_kms=80, ratios={
        "Hbeta": 1 / 4, "[OI]6300": 1 / 2, "[NII]6548": 1 / 3, "Halpha": 1.0, "[NII]6583": 1.0,
        "[SII]6717": 0.8, "[SII]6731": 0.8}),
}
# Filtres de SITELLE : bande, ordre et pas lus dans ORB (orb_data.filter_info) ; λ de référence de
# la résolution (Å) choisie par l'ETC (défaut : centre de la bande).
SITELLE_R_REF = {"SN1": 3745.0, "SN2": 5006.84, "SN3": 6562.8}
SKY_SHORTCUTS = sky_presets.PRESETS    # une seule table de ciels (etc.sky.PRESETS)
SHORTCUTS = {"target": "type", "detector": "mode", "sky": None, "filter": "filter"}


# ======================================================================
# Configuration
# ======================================================================
def _load_yaml(path):
    import yaml
    with open(path, encoding="utf-8") as fh:
        return yaml.safe_load(fh) or {}


def _merge(a, b):
    out = copy.deepcopy(a)
    for k, v in (b or {}).items():
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k] = _merge(out[k], v)
        else:
            out[k] = copy.deepcopy(v)
    return out


def load_config(source="thesee"):
    """Lit un préréglage (nom) ou un fichier YAML (chemin), avec héritage par `base`."""
    if isinstance(source, dict):
        cfg = copy.deepcopy(source)
    else:
        p = Path(str(source)).expanduser()
        if not p.suffix:
            p = PRESETS / f"{source}.yaml"
        if not p.exists():
            raise FileNotFoundError(f"configuration introuvable : {source} "
                                    f"(préréglages : {', '.join(list_presets())})")
        cfg = _load_yaml(p)
    base = cfg.pop("base", None)
    if base:
        cfg = _merge(load_config(base), cfg)
    return cfg


def list_presets():
    return sorted(p.stem for p in PRESETS.glob("*.yaml"))


def apply_overrides(cfg, **kw):
    """Applique les surcharges (voir le docstring du module) et renvoie une nouvelle config."""
    cfg = copy.deepcopy(cfg)
    for key, val in kw.items():
        key = key.replace("__", ".")
        if key in cfg and not isinstance(cfg[key], dict):       # clé de premier niveau (orb)
            cfg[key] = val
            continue
        if "." in key:
            sec, k = key.split(".", 1)
            cfg.setdefault(sec, {})[k] = val
            continue
        if key in cfg and isinstance(cfg[key], dict):
            if isinstance(val, dict):
                cfg[key] = _merge(cfg[key], val)
            elif key == "sky":
                if val not in SKY_SHORTCUTS:
                    raise ValueError(f"ciel inconnu {val!r} ({', '.join(SKY_SHORTCUTS)})")
                cfg["sky"] = _merge(cfg["sky"], SKY_SHORTCUTS[val])
            elif key in SHORTCUTS and SHORTCUTS[key]:
                cfg[key][SHORTCUTS[key]] = val
            else:
                raise ValueError(f"{key}= attend un dict (ou un raccourci)")
            continue
        owners = [s for s, d in cfg.items() if isinstance(d, dict) and key in d]
        if key == "filter":
            owners = ["instrument"]
        if len(owners) == 1:
            cur = cfg[owners[0]][key]
            # un dict s'ajoute à un dict existant (curves={"qe": …} ne change que la QE) ; None l'efface
            cfg[owners[0]][key] = _merge(cur, val) if isinstance(cur, dict) and isinstance(val, dict) else val
        elif not owners:
            raise KeyError(f"paramètre inconnu {key!r} : préciser la section (ex. instrument__{key}=…)")
        else:
            raise KeyError(f"{key!r} est ambigu ({', '.join(owners)}) : écrire section__{key}=…")
    return cfg


def _val(x, unit):
    """Nombre simple (unité implicite) ou Quantity convertie."""
    if x is None:
        return None
    if isinstance(x, u.Quantity):
        return x.to_value(unit)
    return float(x)


def _sitelle_filter(name):
    """{band (Å, Å), order, step_nm, R_ref (Å)} d'un filtre de SITELLE (fichier d'ORB)."""
    if name not in sitelle.FILTERS:
        raise ValueError(f"filtre SITELLE inconnu {name!r} ({', '.join(sitelle.FILTERS)})")
    info = orb_data.filter_info(name)
    lo, hi = info["band_nm"]
    return dict(band=(lo * 10, hi * 10), order=info["order"], step_nm=info["step_nm"],
                R_ref=SITELLE_R_REF.get(name, (lo + hi) * 5))


def _pair(x):
    if x is None:
        return (0.0, 0.0)
    if np.isscalar(x):
        return (float(x), float(x))
    return (float(x[0]), float(x[1]))


# ======================================================================
# Simulation
# ======================================================================
class Simulation:
    """Point d'entrée de l'ETC : une configuration, une simulation, ses figures et son fit.

    Parameters
    ----------
    config : str | Path | dict
        Préréglage (« thesee », « sitelle », voir `list_presets()`), fichier YAML ou dict.
    **overrides
        Surcharges de la configuration (voir le docstring du module).
    """

    def __init__(self, config="thesee", **overrides):
        self.config = apply_overrides(load_config(config), **overrides)
        self.results = None
        self._build()

    # ------------------------------------------------------------------
    def __repr__(self):
        c = self.config
        how = "spectrographe" if (c["instrument"].get("kind") or "fts") == "spectrograph" else c["mode"]["scan"]
        return (f"Simulation({c['instrument'].get('name', 'FTS')}, filtre {c['instrument']['filter']}, "
                f"{how}, détecteur {c['detector']['mode']}, cible {c['target']['type']}, "
                f"{c['observation']['exposure_h']} h)")

    def set(self, **overrides):
        """Change des paramètres et reconstruit l'instrument (les résultats sont effacés)."""
        self.config = apply_overrides(self.config, **overrides)
        self.results = None
        self._build()
        return self

    # ------------------------------------------------------------------
    # Construction
    # ------------------------------------------------------------------
    def _build(self):
        c = self.config
        self.telescope = Telescope(collecting_area=self._area(),
                                   throughput=float(c["telescope"].get("throughput", 1.0)),
                                   name=c["telescope"].get("name", "Telescope"))
        self._filter_lam, filt, self.band = self._filter()
        self.curves = self._curves(self._filter_lam)
        self.curves["filtre"] = filt
        self._filter_t = np.prod(list(self.curves.values()), axis=0)
        self.me_curves = self._curves(self._filter_lam, "me_curves")
        self._me_t = (np.prod(list(self.me_curves.values()), axis=0) if self.me_curves
                      else np.ones_like(self._filter_lam))
        self.kind = str(c["instrument"].get("kind") or "fts")
        if self.kind == "spectrograph":
            self.channels = self._spectrograph_channels()
            self.instrument = self.channels[0]["ins"]
        elif self.kind == "fts":
            self.channels = None
            self.instrument = self._instrument()
        else:
            raise ValueError("instrument.kind : 'fts' (défaut) ou 'spectrograph'")

    @property
    def orb_instrument(self):
        """Configuration d'instrument d'ORB (clé `orb` du YAML : thesee, sitelle, spiomm) ou None."""
        return self.config.get("orb")

    def _area(self):
        """Surface collectrice : telescope.area_m2 (m²), ou « orb » = MIR_SURFACE d'ORB."""
        a = self.config["telescope"].get("area_m2", "orb")
        if isinstance(a, str) and a.strip().lower() == "orb":
            if self.orb_instrument is None:
                raise ValueError("telescope.area_m2: orb demande la clé `orb` (instrument d'ORB)")
            return orb_data.collecting_area(self.orb_instrument)
        return _val(a, u.m**2) * u.m**2

    def extinction(self, lam_nm):
        """k(λ) (mag/masse d'air) de sky.extinction : [k_rouge, k_bleu] (frontière SPLIT_NM),
        « orb » (ATM_EXTINCTION_FILE de l'instrument d'ORB) ou « orb:FICHIER »."""
        lam_nm = np.asarray(lam_nm, float)
        e = self.config["sky"].get("extinction", 0.0)
        if isinstance(e, str):
            spec = "orb:ATM_EXTINCTION_FILE" if e.strip().lower() == "orb" else e
            return orb_data.curve(spec, lam_nm, self.orb_instrument)
        kr, kb = _pair(e)
        return np.where(lam_nm > SPLIT_NM, kr, kb)

    def _curves(self, lam, key="curves"):
        """Courbes de instrument.<key> (curves : transmission hors filtre ; me_curves : facteurs de l'EM), sur lam (Å).

        Chaque entrée : nombre, ou fichier csv « lambda_nm,value » (chemin absolu, ~,
        ou relatif à etc/data/). Hors du domaine du fichier : valeur du bord.
        """
        out = {}
        for name, v in (self.config["instrument"].get(key) or {}).items():
            if v is None:
                continue
            if isinstance(v, (int, float)):
                out[name] = np.full_like(lam, float(v))
                continue
            if str(v).startswith(orb_data.PREFIX):
                out[name] = orb_data.curve(v, lam / 10, self.orb_instrument)
                continue
            path = Path(str(v)).expanduser()
            if not path.is_absolute():
                path = PRESETS.parent / path
            rows = [l for l in path.read_text().splitlines() if l.strip() and not l.startswith("#")]
            d = np.array([[float(x) for x in l.split(",")[:2]] for l in rows[1:]])  # rows[0] : en-tête
            out[name] = np.interp(lam / 10, d[:, 0], d[:, 1])
        return out

    def modulation_efficiency(self, lam_nm=None):
        """EM(λ) : scalaire modulation_efficiency × produit des courbes de instrument.me_curves
        (EM d'ORB pour un filtre SITELLE). λ en nm (défaut : grille du filtre)."""
        lam_nm = self._filter_lam / 10 if lam_nm is None else np.asarray(lam_nm, float)
        if self._orb_filter():
            return np.asarray(sitelle.modulation_efficiency(lam_nm * u.nm), float)
        me = float(self.config["instrument"].get("modulation_efficiency", 1.0))
        return me * np.interp(lam_nm, self._filter_lam / 10, self._me_t)

    def throughput_curves(self):
        """{nom: t(λ)} des courbes, filtre et total (hors EM), λ en nm (clé "lambda_nm")."""
        lam = self._filter_lam
        ok = (lam >= self.band[0] - 200) & (lam <= self.band[1] + 200)
        out = {"lambda_nm": lam[ok] / 10}
        out.update({k: v[ok] for k, v in self.curves.items()})
        out["total"] = self._filter_t[ok] * float(self.config["instrument"].get("throughput", 1.0))
        return out

    def plot_throughput(self, ax=None, include_me=True):
        """Trace chaque courbe, le filtre et le total (× throughput scalaire, × EM si include_me)."""
        import matplotlib.pyplot as plt
        c = self.throughput_curves()
        if ax is None:
            _, ax = plt.subplots(figsize=(8, 4.5))
        lam = c.pop("lambda_nm")
        tot = c.pop("total")
        em = self.modulation_efficiency(lam)
        for k, v in c.items():
            ax.plot(lam, v, lw=1, label=k)
        ax.plot(lam, tot, "k", lw=2, label="total (hors EM)")
        if include_me:
            me = float(self.config["instrument"].get("modulation_efficiency", 1.0))
            lab = f"EM ({me:g}" + (" × courbes)" if self.me_curves else ")")
            ax.plot(lam, tot * em, "k--", lw=1.5, label=f"total × {lab}")
        ax.set_xlabel("λ (nm)"); ax.set_ylabel("transmission"); ax.set_ylim(0, 1.02)
        ax.grid(alpha=0.3); ax.legend(fontsize=8)
        ax.set_title(f"Throughput {self.config['instrument'].get('name', '')} ({self.config['instrument'].get('cameras', 2)} caméras)")
        return ax

    def _orb_filter(self):
        """Vrai si le filtre est une courbe SITELLE d'ORB (transmission: orb et filtre nommé)."""
        ins = self.config["instrument"]
        return ins.get("transmission") == "orb" and isinstance(ins["filter"], str)

    def _filter(self):
        """(λ Å, transmission relative, bande (Å, Å)) du filtre choisi."""
        ins = self.config["instrument"]
        f = ins["filter"]
        lam = np.linspace(3500, 9000, 55001)
        if self._orb_filter():
            lo, hi = _sitelle_filter(f)["band"]
            t = np.asarray(sitelle.transmission(f, lam * u.AA, include_atmosphere=False,
                                                include_telescope=ins.get("include_telescope", True)))
            return lam, t, (float(lo), float(hi))
        if isinstance(f, str):
            if ins.get("filter_file"):
                path = Path(str(ins["filter_file"])).expanduser()
            elif orb_data.has_filter(f):
                path = Path(orb_data.filter_info(f)["path"])     # filtre d'ORB (filter_<nom>.hdf5)
            else:
                raise FileNotFoundError(f"filtre {f!r} absent d'ORB et pas de instrument.filter_file")
            if not path.exists():
                raise FileNotFoundError(f"fichier de filtre introuvable : {path} (instrument.filter_file)")
            import h5py
            with h5py.File(path, "r") as fh:
                sig, tt = np.array(fh["axis"]), np.array(fh["data"])
            t = np.interp(lam, 1e8 / sig[::-1], tt[::-1], left=0, right=0)
            if ins.get("filter_normalize", False):
                t = t / t.max()
            band = ins.get("band_nm")
            if band is None:
                ok = np.where(t > 0.01 * t.max())[0]
                band = (lam[ok[0]] / 10, lam[ok[-1]] / 10)
            return lam, t, (float(band[0]) * 10, float(band[1]) * 10)
        bands = [f] if np.isscalar(f[0]) else f          # [lo, hi] ou [[lo, hi], …] en nm (créneau)
        t = np.zeros_like(lam)
        for lo, hi in bands:
            t[(lam >= lo * 10) & (lam <= hi * 10)] = 1.0
        lo = min(b[0] for b in bands) * 10
        hi = max(b[1] for b in bands) * 10
        return lam, t, (float(lo), float(hi))

    def detector_param(self, key, camera_key, default=None):
        """detector.<key> du YAML ; sinon la valeur du fichier caméra d'ORB (detector.camera,
        camera.<nom>.txt, pour le modèle detector.model) ; sinon `default`."""
        d = self.config["detector"]
        if d.get(key) is not None:
            return float(d[key])
        cam = d.get("camera")
        if cam:
            try:
                return orb_data.camera_value(cam, camera_key, d.get("model"))
            except KeyError:
                pass
        if default is None:
            raise ValueError(f"detector.{key} manquant (ni dans le YAML ni dans le fichier caméra "
                             f"{cam!r} : clé {camera_key})")
        return float(default)

    def _detector(self):
        d = self.config["detector"]
        mode = d["mode"]
        dark = self.detector_param("dark", "DARK", 0.0)
        if mode == "ccd":
            return Detector(bias_noise=self.detector_param("read_noise", "READ_NOISE") * u.electron,
                            dark_current=dark * u.electron / u.s)
        if mode not in ("em", "pc"):
            raise ValueError("detector.mode : 'ccd', 'em' (EMCCD amplifié) ou 'pc' (comptage)")
        gain = self.detector_param("gain", "EM_GAIN_MAX")
        return Detector(bias_noise=self.detector_param("em_read_noise", "EM_READ_NOISE") * gain * u.electron,
                        dark_current=dark * u.electron / u.s,
                        cic=self.detector_param("cic", "CIC", 0.0),
                        frame_time=(1 / self.detector_param("fps_max", "FPS_MAX")) * u.s, emccd_gain=gain,
                        photon_counting=(mode == "pc"),
                        pc_efficiency=self.detector_param("pc_efficiency", "PC_EFFICIENCY", 1.0))

    def _spectrograph_channels(self):
        """Bras du spectrographe dans la bande : [{lo, hi (Å), R, ins (Spectrograph)}].

        instrument.R_channels [[λmin, λmax, R], …] (nm) pour un spectrographe à plusieurs bras ;
        sinon un seul bras sur la bande, de résolution R à R_ref_nm (défaut : centre de la bande).
        La FWHM est constante en Å dans chaque bras (R donné au centre du bras). Les bras qui se
        recouvrent sont coupés au milieu du recouvrement."""
        ins = self.config["instrument"]
        lo, hi = self.band
        if ins.get("R_channels"):
            chans = sorted([float(a) * 10, float(b) * 10, float(r)] for a, b, r in ins["R_channels"])
            ref = None
        else:
            chans = [[lo, hi, float(ins["R"])]]
            ref = ins.get("R_ref_nm")
        for a, b in zip(chans[:-1], chans[1:]):
            if a[1] > b[0]:
                a[1] = b[0] = 0.5 * (a[1] + b[0])
        if ins.get("fiber_arcsec"):
            side, nb = np.sqrt(np.pi) / 2 * float(ins["fiber_arcsec"]), 1   # carré de même surface
        else:
            elem = float(ins.get("element_arcsec", 3.0))
            nb = max(1, int(round(elem / float(ins.get("pixel_arcsec", elem)))))
            side = elem / nb
        out = []
        for a, b, R in chans:
            a, b = max(a, lo), min(b, hi)
            if b <= a:
                continue
            lam_ref = float(ref) * 10 if ref is not None else 0.5 * (a + b)
            sp = Spectrograph(throughput=float(ins.get("throughput", 1.0)),
                              R_halpha=R * 6562.8 / lam_ref, bandwidth=(a * u.AA, b * u.AA),
                              pixel_size=side * u.arcsec, binning=nb, detector=self._detector(),
                              name=ins.get("name", "Spectrographe"))
            out.append(dict(lo=a, hi=b, R=R, ins=sp))
        if not out:
            raise ValueError("aucun bras du spectrographe dans la bande du filtre")
        return out

    def _instrument(self):
        c = self.config
        ins, mode, det = c["instrument"], c["mode"], c["detector"]
        elem = float(ins.get("element_arcsec", 3.0))
        pix = float(ins["pixel_arcsec"])
        nb = max(1, int(round(elem / pix)))
        R = float(ins["R"])
        R_ref = ins.get("R_ref_nm")
        if R_ref is None and self._orb_filter():
            R_ref = _sitelle_filter(ins["filter"])["R_ref"] / 10
        R_ha = R if R_ref is None else r_halpha_for(R, float(R_ref) * 10 * u.AA)
        kw = dict(throughput=float(ins.get("throughput", 1.0)), R_halpha=R_ha,
                  bandwidth=(self.band[0] * u.AA, self.band[1] * u.AA),
                  pixel_size=(elem / nb) * u.arcsec, binning=nb, detector=self._detector(),
                  cameras=int(ins.get("cameras", 2)), zpd_fraction=float(ins.get("zpd_fraction", 0.2)),
                  oversample=int(ins.get("synthesis_oversample", 4)),
                  fps_max=(self.detector_param("fps_max", "FPS_MAX") if det["mode"] in ("em", "pc")
                           else float(det.get("fps_max") or 16.7)),
                  pc_lambda_max=float(det.get("pc_lambda_max", 0.1)),
                  binning_mode=det.get("binning_mode", "software"), name=ins.get("name", "FTS"))
        if self._orb_filter():
            kw["me_curve"] = sitelle.modulation_efficiency
        elif self.me_curves:
            lam_nm = self._filter_lam / 10
            kw["me_curve"] = (lam_nm, self.modulation_efficiency(lam_nm))
        else:
            kw["modulation_efficiency"] = float(ins.get("modulation_efficiency", 1.0))
        scan = mode["scan"]
        if scan == "continuous":
            kw.update(scan_mode="continuous", order=int(ins.get("order") or 0),
                      scan_oversampling=float(mode.get("scan_oversampling", 4)))
        elif scan == "step":
            order, step = ins.get("order"), ins.get("step_nm")
            if self._orb_filter() and order is None:
                sf = _sitelle_filter(ins["filter"])
                order, step = sf["order"], sf["step_nm"]
            kw["order"] = None if order is None else int(order)
            if step is not None:
                import orb.utils.spectrum as ous
                theta = ins.get("off_axis_deg") or 0.0
                if isinstance(theta, str) and theta.strip().lower() == "orb":   # centre du champ (ORB)
                    theta = orb_data.config_value(self.orb_instrument, "OFF_AXIS_ANGLE_CENTER", float)
                kw["step"] = float(step) / ous.theta2corr(float(theta)) * u.nm   # pas × cos θ
            kw["overhead_per_step"] = float(mode.get("overhead_per_step_s", 0.0)) * u.s
        else:
            raise ValueError("mode.scan : 'step' ou 'continuous'")
        kw["overhead_per_cube"] = float(mode.get("overhead_per_cube_s", 0.0)) * u.s
        fp = det.get("frame_policy")
        if fp is None:
            fp = "per_step" if det["mode"] == "ccd" else "optimal"
        kw["frame_policy"] = fp
        return ScanningInterferometer(**kw)

    # ------------------------------------------------------------------
    def _sky(self):
        lo, hi = self.band
        return sky_presets.build(crop=((lo - 5) * u.AA, (hi + 5) * u.AA), **self.config["sky"])

    def target_lines(self):
        """[(nom, λ observé Å, brillance erg/s/cm²/arcsec²)] après extinction atmosphérique."""
        t, s = self.config["target"], self.config["sky"]
        z = float(t.get("z", 0.0))
        if t["type"] == "lines":
            raw = {k: float(v) for k, v in t["lines"].items()}
        else:
            if t["type"] not in TARGETS:
                raise ValueError(f"cible inconnue {t['type']!r} ({', '.join(list(TARGETS) + ['lines'])})")
            spec = TARGETS[t["type"]]
            ref = _val(t.get(spec["ref"]), SB_UNIT)
            if ref is None and spec["ref"] == "halpha" and t.get("halpha_R") is not None:
                ref = _rayleigh_to_sb(float(t["halpha_R"]), 6562.80)
            if ref is None:
                raise ValueError(f"target.{spec['ref']} (erg/s/cm²/arcsec²) est requis pour {t['type']}")
            raw = {k: r * ref for k, r in spec["ratios"].items()}
        X = float(s.get("airmass", 1.0))
        out = []
        for name, sb in raw.items():
            lam0 = LINES[name] if name in LINES else float(name) * 10
            lam = lam0 * (1 + z)
            k = float(self.extinction(lam / 10))
            out.append((name, lam, sb * 10 ** (-0.4 * k * X)))
        return out

    def _scene(self):
        sky = self._sky()
        t = self.config["target"]
        sig = float(t.get("sigma_kms") or TARGETS.get(t["type"], {}).get("sigma_kms", 20))
        lo, hi = self.band
        lines = [(n, l, f) for n, l, f in self.target_lines() if lo - 50 <= l <= hi + 50]
        mk = lambda ll: EmissionLineSpectrum.from_lines(  # noqa: E731
            sky.wavelength, [(l * u.AA, f * SB_UNIT) for _, l, f in ll], sigma_velocity=sig * u.km / u.s)
        src = mk(lines)
        comps = {n: mk([(n, l, f)]) for n, l, f in lines}
        tf = np.interp(sky.wavelength.to_value(u.AA), self._filter_lam, self._filter_t, left=0, right=0)
        app = lambda s: crop_to_bandwidth(sitelle.apply_transmission(s, tf),  # noqa: E731
                                          (lo * u.AA, hi * u.AA))
        cont = self._target_continuum(sky)
        scene = app(sky + src) if cont is None else app(sky + src + cont)
        return scene, {n: app(v) for n, v in comps.items()}, lines, app(sky)

    def _target_continuum(self, sky):
        """Continu de la cible (galaxie, synchrotron…) : target.continuum_ab = μ AB/arcsec² plat en f_ν,
        atténué par l'extinction atmosphérique comme les raies. None si absent. C'est du bruit en plus
        (multiplex), pas du signal : il n'entre pas dans le SNR des raies."""
        mu = self.config["target"].get("continuum_ab")
        if mu is None:
            return None
        lam = sky.wavelength.to_value(u.AA)
        flam = 10 ** (-0.4 * (float(mu) + 48.6)) * 2.998e18 / lam**2
        s = self.config["sky"]
        k = self.extinction(lam / 10)
        flam = flam * 10 ** (-0.4 * k * float(s.get("airmass", 1.0)))
        return sky._clone(flux=flam * sky.flux.unit)

    # ------------------------------------------------------------------
    # Calcul
    # ------------------------------------------------------------------
    def run(self, seed=None):
        """Simule l'observation et renvoie le spectre bruité (Spectrum, e- par bin).

        Le spectre sans bruit, les interférogrammes, les SNR et la cadence restent dans
        `self.results` (et `self.snr`, `self.spectrum_model`, `self.interferogram`…)."""
        c = self.config
        ins, tel = self.instrument, self.telescope
        T = float(c["observation"]["exposure_h"]) * u.h
        seed = c["observation"].get("seed") if seed is None else seed
        if self.kind == "spectrograph":
            return self._run_spectrograph(T, seed)
        scene, comps, lines, sky = self._scene()
        with warnings.catch_warnings(record=True) as wlist:
            warnings.simplefilter("always")
            interf = ins.make_interferogram(scene, tel, T)
            t_step = ins.exposure_per_step(T)
            det, frames = ins._frame_detector(interf, t_step)
            n_pix = ins.cameras * (1 if ins.binning_mode == "chip" else ins.binning**2)
            model = interf.with_noise_model(det, t_step, n_pixels=n_pix)
            noisy = interf.add_noise(det, t_step, rng=np.random.default_rng(seed), n_pixels=n_pix)
            spec_model = ins.reconstruct(model)
            spec_noisy = ins.reconstruct(noisy)
            tpl = {n: ins.reconstruct(ins.make_interferogram(v, tel, T)) for n, v in comps.items()}
        msgs = sorted({str(w.message) for w in wlist if "cadence" in str(w.message)
                       or "comptage" in str(w.message) or "repliement" in str(w.message)})
        for m in msgs:
            warnings.warn(m, stacklevel=2)

        snr = {}
        tmax = float(np.max(self._filter_t))
        for n, l, f in lines:
            t_l = float(np.interp(l, self._filter_lam, self._filter_t))
            if self.band[0] <= l <= self.band[1] and t_l > 0.05 * tmax:
                try:
                    snr[n] = float(line_snr_fit(spec_model, [tpl[n]], [ins.fwhm_at(l * u.AA)]))
                except np.linalg.LinAlgError:
                    snr[n] = float("nan")

        orb_params = self._orb_params(interf, t_step)
        for s in (spec_model, spec_noisy):
            s.meta.update(orb=dict(params=orb_params), filter_band_AA=self.band)
        spec_model.meta["orb"]["interferogram"] = model
        spec_noisy.meta["orb"]["interferogram"] = noisy

        n = ins.n_steps
        ovh = ins.cube_overheads().to_value(u.h)
        self.results = dict(
            spectrum=spec_noisy, spectrum_model=spec_model, interferogram=model,
            interferogram_noisy=noisy, scene=scene, sky=sky, lines=lines, snr=snr, frames=frames,
            warnings=msgs,
            timing=dict(n_steps=n, t_sample_s=t_step.to_value(u.s), exposure_h=T.to_value(u.h),
                        overheads_h=ovh, clock_h=T.to_value(u.h) + ovh,
                        opd_step_nm=interf.opd_step.to_value(u.nm), order=interf.order,
                        zpd_index=interf.zpd_index),
            flux_e_s_pix=float(np.sum(ins.detected_spectrum(scene, tel, 1 * u.s).flux.value))
            / ins.cameras / ins.binning**2 / ins.detector.detection_efficiency)
        return spec_noisy

    def _line_in_filter(self, lam):
        tmax = float(np.max(self._filter_t))
        return (self.band[0] <= lam <= self.band[1]
                and float(np.interp(lam, self._filter_lam, self._filter_t)) > 0.05 * tmax)

    def _run_spectrograph(self, T, seed):
        """run() du spectrographe : chaque bras est observé à part, puis les spectres sont mis bout à bout.

        Poses : mode.min_exposure_s (durée d'une pose, donc une lecture par pose) ou mode.n_exposures ;
        sinon une seule lecture. instrument.sky_fibers : bruit de soustraction du ciel, variance du
        ciel / sky_fibers ajoutée. Les frais (mode.overhead_per_cube_s) s'ajoutent à la pose."""
        c = self.config
        mode, ins, tel = c["mode"], c["instrument"], self.telescope
        T_s = T.to_value(u.s)
        msgs = []
        min_exp, n_exp = mode.get("min_exposure_s"), mode.get("n_exposures")
        if min_exp:
            frame = float(min_exp)
            if T_s < frame:
                msgs.append(f"pose {T_s:.0f} s < pose minimale {frame:.0f} s (mode.min_exposure_s)")
        elif n_exp:
            frame = T_s / int(n_exp)
        else:
            frame = None
        det = self._detector()
        if frame is not None and det.emccd_gain is None:
            det = dataclasses.replace(det, frame_time=frame * u.s)
        n_sky = ins.get("sky_fibers")
        rng = np.random.default_rng(seed)
        scene, comps, lines, sky = self._scene()
        waves, model, noisy, noise, snr, tpls = [], [], [], [], {}, {}
        for ch in self.channels:
            sp = ch["ins"]
            sp.detector = det
            band = (ch["lo"] * u.AA, ch["hi"] * u.AA)
            obs = sp.observe(crop_to_bandwidth(scene, band), tel, T)
            var = obs.meta["noise"].value ** 2
            if n_sky:
                var = var + sp.observe(crop_to_bandwidth(sky, band), tel, T).flux.value / float(n_sky)
            sig = np.sqrt(var)
            obs.meta["noise"] = sig * u.electron
            noisy_flux = obs.flux.value + rng.normal(0.0, sig)
            for n, l, f in lines:
                if ch["lo"] <= l <= ch["hi"] and self._line_in_filter(l):
                    tpl = sp.observe(crop_to_bandwidth(comps[n], band), tel, T)
                    tpls[n] = tpl
                    try:
                        snr[n] = float(line_snr_fit(obs, [tpl], [sp.fwhm_at(l * u.AA)]))
                    except np.linalg.LinAlgError:
                        snr[n] = float("nan")
            waves.append(obs.wavelength.to_value(u.AA))
            model.append(obs.flux.value)
            noisy.append(noisy_flux)
            noise.append(sig)
        meta = dict(noise=np.concatenate(noise) * u.electron, filter_band_AA=self.band,
                    channels=[(ch["lo"], ch["hi"], ch["R"]) for ch in self.channels])
        lam = np.concatenate(waves) * u.AA
        spec_model = Spectrum(wavelength=lam, flux=np.concatenate(model) * u.electron, meta=dict(meta))
        spec_noisy = Spectrum(wavelength=lam, flux=np.concatenate(noisy) * u.electron, meta=dict(meta))
        for m in msgs:
            warnings.warn(m, stacklevel=3)
        ovh = float(mode.get("overhead_per_cube_s", 0.0)) / 3600
        n_reads = 1 if frame is None else int(np.ceil(T_s / frame))
        self.results = dict(
            spectrum=spec_noisy, spectrum_model=spec_model, interferogram=None, interferogram_noisy=None,
            scene=scene, sky=sky, lines=lines, snr=snr, frames=dict(n_exposures=n_reads), warnings=msgs,
            templates=tpls,
            timing=dict(exposure_h=T.to_value(u.h), overheads_h=ovh, clock_h=T.to_value(u.h) + ovh,
                        n_exposures=n_reads, exposure_s=T_s / n_reads),
            flux_e_s_pix=float(np.sum(spec_model.flux.value)) / T_s / max(1, self.instrument.binning**2))
        return spec_noisy

    def _orb_params(self, interf, t_step):
        ins = self.config["instrument"]
        orb_ins = self.orb_instrument or "sitelle"
        nm_laser = ins.get("nm_laser") or orb_data.config_value(orb_ins, "CALIB_NM_LASER", float)
        return dict(step=float(interf.opd_step.to_value(u.nm)), order=int(interf.order),
                    zpd_index=int(interf.zpd_index), step_nb=int(interf.size),
                    calib_coeff=1.0, calib_coeff_orig=1.0, nm_laser=float(nm_laser),
                    apodization=1.0, filter_name=str(ins["filter"]) if isinstance(ins["filter"], str) else "custom",
                    filter_cm1_min=1e8 / self.band[1], filter_cm1_max=1e8 / self.band[0],
                    exposure_time=float(u.Quantity(t_step).to_value(u.s)), wavenumber=True,
                    instrument=orb_ins, camera=0)

    def _need(self):
        if self.results is None:
            self.run()
        return self.results

    # raccourcis
    spectrum = property(lambda self: self._need()["spectrum"])
    spectrum_model = property(lambda self: self._need()["spectrum_model"])
    interferogram = property(lambda self: self._need()["interferogram"])
    interferogram_noisy = property(lambda self: self._need()["interferogram_noisy"])
    snr = property(lambda self: self._need()["snr"])

    def summary(self):
        """Résumé texte (configuration, échantillonnage, cadence, flux, SNR)."""
        r = self._need()
        tm, fr = r["timing"], r["frames"]
        if self.kind == "spectrograph":
            lines = [repr(self),
                     "bras : " + ", ".join(f"{a / 10:.0f}–{b / 10:.0f} nm (R {R:.0f})"
                                           for a, b, R in r["spectrum"].meta["channels"]),
                     f"pose {tm['exposure_h']:.2f} h en {tm['n_exposures']} pose(s) + frais "
                     f"{tm['overheads_h']:.2f} h = {tm['clock_h']:.2f} h",
                     "SNR : " + ", ".join(f"{k} {v:.1f}" for k, v in r["snr"].items())]
            return "\n".join(lines + [f"attention : {m}" for m in r["warnings"]])
        lines = [repr(self),
                 f"bande {self.band[0] / 10:.1f}–{self.band[1] / 10:.1f} nm, ordre {tm['order']}, "
                 f"pas OPD {tm['opd_step_nm']:.1f} nm, {tm['n_steps']} échantillons de {tm['t_sample_s']:.3g} s",
                 f"pose {tm['exposure_h']:.2f} h + frais {tm['overheads_h']:.2f} h = {tm['clock_h']:.2f} h",
                 f"flux moyen {r['flux_e_s_pix']:.3g} e-/s/pixel/caméra ; cadence "
                 f"{fr.get('cadence_hz', float('nan')):.3g} im/s"
                 + (f", λ_PC {fr['pc_lambda_mean']:.3g}" if "pc_lambda_mean" in fr else ""),
                 "SNR : " + ", ".join(f"{k} {v:.1f}" for k, v in r["snr"].items())]
        lines += [f"attention : {m}" for m in r["warnings"]]
        return "\n".join(lines)

    # ------------------------------------------------------------------
    # Figures
    # ------------------------------------------------------------------
    def _segments(self):
        """Parties contiguës de la bande où le filtre dépasse 5 % de son maximum (nm)."""
        lam, t = self._filter_lam, self._filter_t
        ok = (t > 0.05 * t.max()) & (lam >= self.band[0]) & (lam <= self.band[1])
        if self.kind == "spectrograph":     # un panneau par bras
            out = []
            for ch in self.channels:
                m = ok & (lam >= ch["lo"]) & (lam <= ch["hi"])
                if m.any():
                    out.append((lam[m][0] / 10 - 1, lam[m][-1] / 10 + 1))
            return out or [(self.band[0] / 10, self.band[1] / 10)]
        idx = np.flatnonzero(ok)
        if idx.size == 0:
            return [(self.band[0] / 10, self.band[1] / 10)]
        cuts = np.flatnonzero(np.diff(idx) > 1)
        starts = np.r_[idx[0], idx[cuts + 1]]
        ends = np.r_[idx[cuts], idx[-1]]
        return [(lam[a] / 10 - 1, lam[b] / 10 + 1) for a, b in zip(starts, ends)]

    def _plot_spectra(self, fig, gs, row, segs, r):
        s, sm = r["spectrum"], r["spectrum_model"]
        lam, lam_m = s.wavelength.to_value(u.nm), sm.wavelength.to_value(u.nm)
        for k, (a, b) in enumerate(segs):
            ax = fig.add_subplot(gs[row, k])
            m = (lam >= a) & (lam <= b)
            mm = (lam_m >= a) & (lam_m <= b)
            ax.plot(lam[m], s.flux.value[m], color="C0", lw=0.6, label="avec bruit")
            ax.plot(lam_m[mm], sm.flux.value[mm], color="k", lw=0.9, label="sans bruit")
            top = np.nanmax(sm.flux.value[mm]) if mm.any() else 1.0
            for n, l, _ in r["lines"]:
                if n in r["snr"] and a <= l / 10 <= b:
                    ax.annotate(f"{n} ({r['snr'][n]:.0f})", (l / 10, top), rotation=90, fontsize=7,
                                color="C3", ha="center", va="bottom", xytext=(0, 4),
                                textcoords="offset points")
            ax.set_ylim(top=top * 1.6 if top > 0 else None)
            ax.set_xlim(a, b)
            ax.set_xlabel("λ (nm)")
            if k == 0:
                ax.set_ylabel("e⁻ par bin")
                ax.legend(fontsize=8, loc="upper left")
            ax.grid(alpha=0.3)

    def plot(self, zoom=None, figsize=(11, 7.5)):
        """Interférogramme (avec et sans bruit) et spectre (avec et sans bruit).

        Le spectre est tracé sur chaque partie du filtre (deux panneaux pour SN2+SN3).
        zoom : (λmin, λmax) en nm pour un seul panneau de spectre."""
        import matplotlib.pyplot as plt
        r = self._need()
        segs = [tuple(zoom)] if zoom else self._segments()
        if self.kind == "spectrograph":
            fig = plt.figure(figsize=(figsize[0], figsize[1] * 0.55))
            gs = fig.add_gridspec(1, len(segs))
            self._plot_spectra(fig, gs, 0, segs, r)
            fig.suptitle(repr(self) + " — spectre : raie (SNR attendu)", fontsize=9)
            fig.tight_layout()
            return fig
        fig = plt.figure(figsize=figsize)
        gs = fig.add_gridspec(2, len(segs))
        ax0 = fig.add_subplot(gs[0, :])
        ig, ign = r["interferogram"], r["interferogram_noisy"]
        opd = ig.opd.to_value(u.um)
        ax0.plot(opd, ign.signal.value, color="0.65", lw=0.5, label="avec bruit")
        ax0.plot(opd, ig.signal.value, color="k", lw=0.7, label="sans bruit")
        ax0.set_xlabel("OPD (µm)")
        ax0.set_ylabel("e⁻ par échantillon")
        ax0.set_title(f"Interférogramme ({r['timing']['n_steps']} échantillons, ordre {ig.order})")
        ax0.legend(fontsize=8)
        ax0.grid(alpha=0.3)
        self._plot_spectra(fig, gs, 1, segs, r)
        fig.suptitle(repr(self) + " — spectre : raie (SNR attendu)", fontsize=9)
        fig.tight_layout()
        return fig

    # ------------------------------------------------------------------
    # ORB
    # ------------------------------------------------------------------
    def fit_orb(self, lines=None, noisy=True, fmodel="sincgauss", **kwargs):
        """Fit ORB (orb.fft.Spectrum.fit) du spectre simulé.

        lines : noms ORB (défaut : raies de la cible dans le filtre). Par défaut, modèle
        sincgauss (les raies simulées ont une largeur gaussienne sigma_kms), une vitesse et un
        élargissement communs. kwargs : ceux d'ORB (pos_def, pos_cov, sigma_def, sigma_cov…).
        Les erreurs d'ORB suivent sa propre convention (bruit de la partie complexe, mise à
        l'échelle par le chi² réduit) : le SNR attendu est `self.snr` (borne de Fisher)."""
        if self.kind != "fts":
            raise NotImplementedError(
                "fit_orb() ne vaut que pour un FTS (ORB ajuste des raies sinc/sincgauss d'interférogramme). "
                "Pour un spectrographe : self.snr (borne de Fisher) ; spectrum.convert_to_orb() donne un "
                "orb.core.Cm1Vector1d si besoin.")
        r = self._need()
        spec = r["spectrum"] if noisy else r["spectrum_model"]
        if lines is None:
            lines = [n for n in r["snr"] if n in LINES]
        t = self.config["target"]
        kwargs.setdefault("pos_def", "1")
        kwargs.setdefault("pos_cov", float(t.get("velocity_kms", 0.0)))
        if fmodel == "sincgauss":
            kwargs.setdefault("sigma_def", "1")
            kwargs.setdefault("sigma_cov", float(t.get("sigma_kms")
                                                 or TARGETS.get(t["type"], {}).get("sigma_kms", 20)))
        return spec.convert_to_orb().fit(list(lines), fmodel=fmodel, **kwargs)


def _rayleigh_to_sb(R, lam_AA):
    """Brillance (erg/s/cm²/arcsec²) d'une raie de R rayleighs à λ."""
    from astropy.constants import h, c
    e = (h * c / (lam_AA * u.AA)).to_value(u.erg)
    sr = (1 * u.arcsec**2).to_value(u.sr)
    return R * 1e6 / (4 * np.pi) * e * sr
