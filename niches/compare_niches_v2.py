"""
Comparatif révisé (C) : iFTS compact vs SITELLE, THÉSÉE, LVM, Dragonfly.

    python niches/compare_niches_v2.py [--variants ref,omm,...] [--niches cygnus,...]

Configuration : niches/config/{niches,instruments,run}.yaml (B9).
Utilise les nouvelles options de l'ETC (branche etc-verif) :
  ScanningInterferometer (A2 suréchantillonnage, pas imposé SITELLE, deux
  sorties, cadence EMCCD B4, EM(λ) B7), courbes ORB de SITELLE (etc.sitelle),
  ciels prédéfinis (etc.skies), détecteurs (etc.detectors), ajustement de
  Fisher et ajustement conjoint (etc.snr).

Sorties (niches/v2/) :
  niches_v2.csv                 une ligne par (variante, niche, instrument, élément, F²)
  niches_v2_<variante>.png/.pdf  figure à deux panneaux
  rapports_v2.csv               compact 4×B / SITELLE CCD et compact 4×B / LVM
"""

from __future__ import annotations

import argparse
import csv
import sys
import warnings
from pathlib import Path

import numpy as np
import yaml

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

import astropy.units as u  # noqa: E402
from astropy.constants import h, c  # noqa: E402

from etc.emission import EmissionLineSpectrum  # noqa: E402
from etc.telescope import Telescope  # noqa: E402
from etc.spectrograph import Spectrograph  # noqa: E402
from etc.detector import Detector  # noqa: E402
from etc.snr import line_snr_fit, joint_line_fit  # noqa: E402
from etc.common import crop_to_bandwidth  # noqa: E402
from etc.fts_modes import ScanningInterferometer, r_halpha_for, resolution_table  # noqa: E402
from etc import sitelle, skies, detectors  # noqa: E402

CFG = {k: yaml.safe_load(open(HERE / "config" / f"{k}.yaml")) for k in ("niches", "instruments", "run")}
NICHES, INST, RUN = CFG["niches"], CFG["instruments"], CFG["run"]
COMMON = INST.pop("common")
OUT = HERE / "v2"
OUT.mkdir(exist_ok=True)
C_KMS = 299792.458
SNR_GOAL = RUN["snr_goal"]
SIGMA = RUN["line_sigma_kms"]
OS = RUN["fts_oversample"]

LINE_COMPONENTS = {
    "Ha": [(6562.80, 1.0)], "NII": [(6583.45, 1.0)],
    "SII": [(6716.44, 0.58), (6730.82, 0.42)], "OIII": [(5006.84, 1.0)],
    "Hb": [(4861.33, 1.0)], "OII": [(3727.40, 1.0)],
}
COMPANIONS = {"NII": (6548.05, 1 / 2.95), "OIII": (4958.91, 1 / 2.98)}
LABEL = {"Ha": "Hα", "NII": "[NII]6583", "SII": "[SII]6716+6731", "SII6716": "[SII]6716",
         "SII6731": "[SII]6731", "OIII": "[OIII]5007", "Hb": "Hβ", "OII": "[OII]3727"}
GROUPS = {"OII": (372.7, 0.3), "Hb": (486.1, 0.0), "OIII": (498.0, 4.8),
          "HaNII": (656.6, 3.6), "SII": (672.4, 1.44)}
LINE2GROUP = {"OII": "OII", "Hb": "Hb", "OIII": "OIII", "Ha": "HaNII", "NII": "HaNII", "SII": "SII"}
RED = {"Ha", "NII", "SII"}


def resolve(key):
    d = dict(INST[key])
    if "same_as" in d:
        base = resolve(d.pop("same_as"))
        base.update(d)
        d = base
    if "filters_from" in d:
        d["filters"] = INST[d.pop("filters_from")]["filters"]
    return d


# ======================================================================
# Scènes
# ======================================================================
SB = u.erg / u.s / u.cm**2 / u.arcsec**2


def rayleigh_to_sb(R, lam):
    ph = R * 1e6 / (4 * np.pi) * u.ph / u.s / u.cm**2 / u.sr
    return (ph * (h * c / (lam * u.AA)).to(u.erg) / u.ph).to(SB)


def scene_lines(n):
    """[(lambda, flux)] de toutes les raies présentes (requises + compagnes)."""
    out = []
    for key, r in n["ratios"].items():
        for lam, frac in LINE_COMPONENTS[key]:
            out.append((lam, n["Ha_R"] * r * frac))
        if key in COMPANIONS:
            lam, frac = COMPANIONS[key]
            out.append((lam, n["Ha_R"] * r * frac))
    return out


def requirements(n, variant):
    """{nom: [lambda des composantes]} des raies à amener à SNR 5."""
    keys = [k for k in n["ratios"] if variant["lines"] == "all" or k in RED]
    req = {}
    for k in keys:
        comps = [lam for lam, _ in LINE_COMPONENTS[k]]
        if k == "SII" and variant["sii"] == "separate":
            req["SII6716"], req["SII6731"] = [comps[0]], [comps[1]]
        else:
            req[k] = comps
    return req


def req_group(name):
    return LINE2GROUP["SII" if name.startswith("SII") else name]


class Scene:
    def __init__(self, n, sky):
        self.sky = sky
        self.lines = scene_lines(n)
        grid = sky.wavelength
        full = EmissionLineSpectrum.from_lines(
            grid, [(l * u.AA, rayleigh_to_sb(f, l)) for l, f in self.lines],
            sigma_velocity=SIGMA * u.km / u.s)
        self.full = sky._clone(flux=sky.flux + full.flux)
        self.comp = {}
        for l, f in self.lines:
            one = EmissionLineSpectrum.from_lines(grid, [(l * u.AA, rayleigh_to_sb(f, l))],
                                                  sigma_velocity=SIGMA * u.km / u.s)
            self.comp[round(l, 2)] = sky._clone(flux=one.flux)
        self.flux_R = {round(l, 2): f for l, f in self.lines}

    def line(self, lam, v=0.0, s=SIGMA):
        f = self.flux_R[round(lam, 2)]
        lam_v = lam * (1 + v / C_KMS)
        one = EmissionLineSpectrum.from_lines(self.sky.wavelength,
                                              [(lam_v * u.AA, rayleigh_to_sb(f, lam))],
                                              sigma_velocity=s * u.km / u.s)
        return self.sky._clone(flux=one.flux)


def masked(spec, bands):
    lam = spec.wavelength.to_value(u.AA)
    m = np.zeros(lam.shape, bool)
    for lo, hi in bands:
        m |= (lam >= lo) & (lam <= hi)
    return spec._clone(flux=spec.flux * m)


def group_band_AA(g, v):
    lam, span = GROUPS[g]
    w = span + 2 * lam * v / C_KMS + 1.0
    return (lam - w / 2) * 10, (lam + w / 2) * 10


# ======================================================================
# Résolution en temps
# ======================================================================
def solve_time(f, t0=3600.0):
    f0 = f
    def f(t):
        r = f0(t)
        if not np.isfinite(r[0]) or r[0] <= 0:
            raise RuntimeError(f"SNR non défini à t = {t:.3g} s")
        return r
    t_prev, r_prev = t0, f(t0)
    t = t0 * (SNR_GOAL / r_prev[0]) ** 2
    r = f(t)
    for _ in range(20):
        if abs(r[0] / SNR_GOAL - 1) < 1e-3:
            break
        p = np.log(r[0] / r_prev[0]) / np.log(t / t_prev) if t != t_prev else 0.5
        p = float(np.clip(p, 0.3, 1.5))
        t_prev, r_prev = t, r
        t = t * (SNR_GOAL / r[0]) ** (1 / p)
        r = f(t)
    return t, r


def element_pixels(elem, pix):
    nb = max(1, int(round(elem / pix)))
    return nb, elem / nb


def make_detector(spec, mode=None):
    d = spec["detector"]
    if d["name"] == "ccd":
        return detectors.ccd(read_noise=d.get("read_noise", 3.5))
    return detectors.emccd(mode)


# ======================================================================
# FTS
# ======================================================================
def fts_cubes(spec, n, variant, sc):
    """Liste de cubes : (nom, raies requises, scène, gabarits, kwargs)."""
    req = requirements(n, variant)
    cubes = []
    if spec["kind"] == "stepscan":
        for fname, fd in spec["filters"].items():
            sel = {k: v for k, v in req.items() if req_group(k) in fd["groups"]}
            if not sel:
                continue
            lo, hi = fd["band_AA"]
            band = (lo * u.AA, hi * u.AA)
            t = sitelle.transmission(fname, sc.sky.wavelength, include_atmosphere=False)
            scene = crop_to_bandwidth(sitelle.apply_transmission(sc.full, t), band)
            comps = {k: crop_to_bandwidth(sitelle.apply_transmission(v, t), band)
                     for k, v in sc.comp.items() if lo <= k <= hi}
            lw = lambda s, t=t, band=band: crop_to_bandwidth(sitelle.apply_transmission(s, t), band)
            kw = dict(throughput=1.0, R_halpha=r_halpha_for(fd["R"], fd["R_ref_AA"] * u.AA),
                      bandwidth=band, order=fd["order"],
                      step=fd["step_nm"] * np.cos(np.deg2rad(spec.get("off_axis_deg", 0.0))) * u.nm,
                      me_curve=sitelle.modulation_efficiency)
            cubes.append((fname, sel, scene, comps, lw, kw))
    else:
        groups = sorted({req_group(k) for k in req})
        bands = [group_band_AA(g, n["v_kms"]) for g in groups]
        lo, hi = min(b[0] for b in bands), max(b[1] for b in bands)
        win = (lo * u.AA, hi * u.AA)
        tr = spec["transmission"]
        if callable(tr):  # transmission(lambda) terme par terme, appliquée à la scène
            tt = np.asarray(tr(sc.sky.wavelength), float)
            app = lambda s_, tt=tt: sitelle.apply_transmission(s_, tt)
            thr = 1.0
        else:
            app = lambda s_: s_
            thr = tr
        scene = masked(crop_to_bandwidth(app(sc.full), win), bands)
        comps = {k: masked(crop_to_bandwidth(app(v), win), bands) for k, v in sc.comp.items()
                 if lo <= k <= hi}
        lw = lambda s, win=win, bands=bands, app=app: masked(crop_to_bandwidth(app(s), win), bands)
        kw = dict(throughput=thr, R_halpha=float(spec["R"]), bandwidth=win,
                  order=spec["order"])
        if "modulation_efficiency_curve" in spec:
            mc = spec["modulation_efficiency_curve"]
            kw["me_curve"] = (np.array(mc["lambda_nm"], float), np.array(mc["ME"], float))
        else:
            kw["modulation_efficiency"] = spec.get("modulation_efficiency", 1.0)
        cubes.append(("multi", req, scene, comps, lw, kw))
    return cubes


def frame_policy(spec, det):
    fp = spec.get("frame_policy", "detector")
    if isinstance(fp, dict):
        return fp["pc" if det.photon_counting else "em"]
    return fp


def fts_cube_time(spec, det, cube, elem, variant, sc):
    fname, sel, scene, comps, lw, kw = cube
    nb, pix = element_pixels(elem, spec["pixel_arcsec"])
    ins = ScanningInterferometer(pixel_size=pix * u.arcsec, binning=nb, detector=det,
                                 zpd_fraction=spec.get("zpd_fraction", 0.2), oversample=OS, cameras=spec["cameras"],
                                 frame_policy=frame_policy(spec, det),
                                 overhead_per_step=spec.get("overhead_per_step_s", 0) * u.s,
                                 **kw)
    tel = Telescope(collecting_area=spec["area_m2"] * u.m**2)
    tpl1 = {k: ins.observe(v, tel, 1 * u.s).flux.value for k, v in comps.items()}
    fw = lambda lam: ins.fwhm_at(lam * u.AA).to_value(u.AA)
    joint = None
    if variant["measure"] == "joint":
        all_lams = [l for comps_ in sel.values() for l in comps_]
        jcache = {}

        def tmpl1(lam0, v, s):
            k = (round(lam0, 2), round(v, 4), round(s, 4))
            if k not in jcache:
                jcache[k] = ins.observe(lw(sc.line(lam0, v, s)), tel, 1 * u.s).flux.value
            return jcache[k]
        joint = (all_lams, tmpl1)
    flags = set()

    def f(T):
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            obs = ins.observe(scene, tel, T * u.s)
        if any("comptage" in str(x.message) for x in w):
            flags.add("PC λ>0,3")
        if not obs.meta["frames"]["pc_ok"]:
            flags.add("PC : cadence > fps max")
        snrs = {}
        if joint is None:
            for name, lams in sel.items():
                tp = [obs._clone(flux=tpl1[round(l, 2)] * T * u.electron) for l in lams]
                snrs[name] = line_snr_fit(obs, tp, [fw(l) for l in lams])
        else:
            all_lams, tmpl1 = joint
            lines = {f"{l:.2f}": (l, tpl1[round(l, 2)].sum() * T) for l in all_lams}
            groups = {name: [f"{l:.2f}" for l in lams] for name, lams in sel.items()}
            res = joint_line_fit(obs, lambda l0, v, s: tmpl1(l0, v, s) * T, lines,
                                 v0=0.0, s0=SIGMA, dv=2.0, ds=2.0, fwhm=fw, groups=groups)
            snrs = {name: res["snr"][name] for name in sel}
        lim = min(snrs, key=snrs.get)
        return snrs[lim], lim, obs.meta["frames"]

    T, (_, lim, frames) = solve_time(f)
    if det.emccd_gain is not None:
        # le balayage ne peut pas aller plus vite qu'une image par échantillon à fps max
        t_min = ins.n_steps / ins.fps_max
        if T < t_min:
            flags.add(f"pose portée au minimum de cadence ({t_min:.0f} s)")
            T = t_min
            frames = ins.observe(scene, tel, T * u.s).meta["frames"]
        if det.photon_counting and frames["rate_e_per_pix_s"] > ins.pc_lambda_max * ins.fps_max:
            flags.add("PC saturé (> 0,1 e-/pixel/image à fps max)")
    flags.discard("PC : cadence > fps max")
    lines_R = {LABEL.get(k, k): lams[0] * u.AA for k, lams in sel.items()}
    return dict(T=T, lim=lim, frames=frames, flags=flags, n_steps=ins.n_steps,
                ovh=ins.cube_overheads().to_value(u.s), R=resolution_table(ins, lines_R),
                nb=nb, pix=pix)


# ======================================================================
# LVM et Dragonfly
# ======================================================================
def lvm_time(spec, n, variant, sc):
    side = np.sqrt(np.pi) / 2 * spec["fiber_arcsec"]
    tel = Telescope(collecting_area=spec["area_m2"] * u.m**2)
    det = Detector(bias_noise=spec["read_noise_per_bin"] * u.electron,
                   dark_current=0.002 * u.electron / u.s, frame_time=spec["min_exposure_s"] * u.s)
    setups = []
    R_out = {}
    for name, lams in requirements(n, variant).items():
        Rch = next(r for lo, hi, r in spec["R_channels"] if lo <= lams[0] <= hi)
        band = ((min(lams) - 80) * u.AA, (max(lams) + 80) * u.AA)
        ins = Spectrograph(throughput=spec["transmission"], R_halpha=Rch * 6562.8 / lams[0],
                           bandwidth=band, pixel_size=side * u.arcsec, detector=det)
        sky_e = ins.observe(crop_to_bandwidth(sc.sky, band), tel, 1 * u.s).flux.value
        tpl1 = [ins.observe(crop_to_bandwidth(sc.comp[round(l, 2)], band), tel, 1 * u.s).flux.value
                for l in lams]
        setups.append((name, lams, ins, band, sky_e, tpl1))
        R_out[LABEL.get(name, name)] = Rch

    def f(T):
        snrs = {}
        for name, lams, ins, band, sky_e, tpl1 in setups:
            obs = ins.observe(crop_to_bandwidth(sc.full, band), tel, T * u.s)
            noise2 = obs.meta["noise"].value ** 2 + sky_e * T / spec["sky_fibers"]
            obs.meta["noise"] = np.sqrt(noise2) * u.electron
            tp = [obs._clone(flux=t1 * T * u.electron) for t1 in tpl1]
            snrs[name] = line_snr_fit(obs, tp, [ins.fwhm_at(l * u.AA).to_value(u.AA) for l in lams])
        lim = min(snrs, key=snrs.get)
        return snrs[lim], lim, {}

    T, (_, lim, _) = solve_time(f)
    return dict(T=max(T, spec["min_exposure_s"]), lim=lim, R=R_out)


def band_e(spec_s, lo, hi, area, eta, omega, T):
    s = crop_to_bandwidth(spec_s, (lo * u.AA, hi * u.AA))
    dl = np.diff(s.pixel_edges())
    return float(np.sum((s.flux * omega * u.arcsec**2 * area * u.m**2 * eta * dl * T * u.s
                         / (h * c / s.wavelength)).decompose().value))


def dragonfly_time(spec, n, variant, sc, elem):
    a = np.pi / 4 * spec["lens_diameter_m"] ** 2
    NL = spec["n_lenses"]
    det = Detector(bias_noise=spec["read_noise"] * u.electron, dark_current=0.002 * u.electron / u.s,
                   frame_time=spec["frame_time_s"] * u.s)
    npix = (elem / spec["pixel_arcsec"]) ** 2
    cont = bool(n.get("continuum", False))
    req = requirements(n, variant)
    if "SII6716" in req:
        return None  # filtres de 0,8 nm + vitesse : 6716 et 6731 non séparables
    t_tot, t_max, lim, nf = 0.0, -1, None, 0
    for name, lams in req.items():
        lc = float(np.mean(lams))
        w = spec["filter_core_nm"] * 10 + 2 * lc * n["v_kms"] / C_KMS + (max(lams) - min(lams))
        lo, hi = lc - w / 2, lc + w / 2
        woff = spec["offband_width_nm"] * 10

        def f(T, lo=lo, hi=hi):
            tot = band_e(sc.full, lo, hi, a, spec["transmission"], elem**2, T)
            bkg = band_e(sc.sky, lo, hi, a, spec["transmission"], elem**2, T)
            var = NL * float(det.variance(tot / 1, T * u.s, n_pixels=npix))
            if cont:  # pose hors bande de même durée, filtre de 30 nm, mise à l'échelle w/woff
                off = bkg * woff / w
                var += (w / woff) ** 2 * NL * float(det.variance(off, T * u.s, n_pixels=npix))
            return NL * (tot - bkg) / np.sqrt(var), name, {}

        T, _ = solve_time(f)
        t_tot += T * (2 if cont else 1)
        nf += 2 if cont else 1
        if T > t_max:
            t_max, lim = T, name
    return dict(T=t_tot, lim=lim, n_filters=nf)


# ======================================================================
# Boucle
# ======================================================================
def n_pointings(area, field):
    return max(1, int(np.ceil(area / field - 1e-9)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--variants", default=",".join(RUN["variants"]))
    ap.add_argument("--niches", default=",".join(NICHES))
    args = ap.parse_args()
    rows = []
    sky_cache = {}
    for vname in args.variants.split(","):
        var = RUN["variants"][vname]
        niches = [k for k in args.niches.split(",") if k in var.get("niches", NICHES)]
        if var["sky"] not in sky_cache:
            sky_cache[var["sky"]] = skies.sky(var["sky"], crop=(3600 * u.AA, 7000 * u.AA))
        sky = sky_cache[var["sky"]]
        for nk in niches:
            n = NICHES[nk]
            sc = Scene(n, sky)
            for elem in COMMON["elements_arcsec"]:
                etag = f"{elem:g}″"
                for ikey in INST:
                    spec = resolve(ikey)
                    base = dict(variant=vname, sky=var["sky"], niche=n["name"], instrument=spec["label"],
                                key=ikey, element=etag)
                    if spec["kind"] in ("stepscan", "continuous"):
                        if ikey in ("thesee6", "compact4"):
                            continue  # dérivés plus bas
                        for mode in spec.get("modes", [None]):
                            det = make_detector(spec, mode)
                            f2 = "1" if mode in (None, "pc") else "2"
                            cubes = fts_cubes(spec, n, var, sc)
                            res = [fts_cube_time(spec, det, cb, elem, var, sc) for cb in cubes]
                            T = sum(r["T"] for r in res)
                            ovh_cube = sum(r["ovh"] + COMMON["laser_calibration_s"]
                                           + spec.get("overhead_per_cube_s", 0) for r in res)
                            ovh = ovh_cube + COMMON["pointing_overhead_s"]
                            lim = "; ".join((LABEL.get(r["lim"], r["lim"]) if cb[0] == "multi"
                                             else f"{cb[0]}:{LABEL.get(r['lim'], r['lim'])}")
                                            for r, cb in zip(res, cubes))
                            Rtxt = "; ".join(f"{k}={v:.0f}" for r in res for k, v in r["R"].items())
                            fr = res[0]["frames"]
                            common = dict(F2=f2, t_pose_pointe_s=T, frais_pointe_s=ovh,
                                          frais_detail=f"pas+cube {ovh_cube - COMMON['laser_calibration_s'] * len(res):.0f} s, laser {COMMON['laser_calibration_s'] * len(res)} s, pointage {COMMON['pointing_overhead_s']} s",
                                          n_cubes=len(res), raie_limitante=lim, R_par_raie=Rtxt,
                                          n_pas=" ".join(str(r["n_steps"]) for r in res),
                                          images_par_cube=" ".join(str(r["frames"]["n_images"]) for r in res),
                                          cadence_hz=f"{fr['cadence_hz']:.3g}",
                                          notes=", ".join(sorted(set().union(*[r["flags"] for r in res]))))
                            variants = [(ikey, spec, 1)]
                            if ikey == "thesee12":
                                variants.append(("thesee6", resolve("thesee6"), 1))
                            if ikey == "compact":
                                variants.append(("compact4", resolve("compact4"), 4))
                            for k2, s2, units in variants:
                                npt = n_pointings(n["area_deg2"], (s2["field_arcmin"] / 60) ** 2)
                                pose_h = npt * T / 3600 / units
                                frais_h = npt * ovh / 3600 / units
                                rows.append(dict(base, instrument=s2["label"], key=k2, n_pointes=npt,
                                                 pose_totale_h=pose_h, frais_totaux_h=frais_h,
                                                 temps_total_h=pose_h + frais_h,
                                                 duree_ans=(pose_h + frais_h) / (8 * s2["nights_per_year"]),
                                                 **common))
                            print(f"{vname:7s} {nk:7s} {etag:5s} {ikey:14s} F²={f2} T={T:10.0f} s "
                                  f"ovh={ovh:6.0f} s [{lim}] {common['notes']}", flush=True)
                    elif spec["kind"] == "fiber_spectrograph":
                        if elem not in spec["elements"]:
                            continue
                        r = lvm_time(spec, n, var, sc)
                        npt = n_pointings(n["area_deg2"], spec["field_deg2"])
                        ovh = COMMON["pointing_overhead_s"]
                        rows.append(dict(base, F2="1", t_pose_pointe_s=r["T"], frais_pointe_s=ovh,
                                         frais_detail=f"pointage {ovh} s", n_cubes=1,
                                         raie_limitante=LABEL.get(r["lim"], r["lim"]),
                                         R_par_raie="; ".join(f"{k}={v}" for k, v in r["R"].items()),
                                         n_pas="", images_par_cube="", cadence_hz="", notes="",
                                         n_pointes=npt, pose_totale_h=npt * r["T"] / 3600,
                                         frais_totaux_h=npt * ovh / 3600,
                                         temps_total_h=npt * (r["T"] + ovh) / 3600, duree_ans=""))
                        print(f"{vname:7s} {nk:7s} {etag:5s} lvm            T={r['T']:10.0f} s", flush=True)
                    elif spec["kind"] == "imager":
                        r = dragonfly_time(spec, n, var, sc, elem)
                        npt = n_pointings(n["area_deg2"], spec["field_deg2"])
                        if r is None:
                            rows.append(dict(base, F2="1", t_pose_pointe_s="", frais_pointe_s="",
                                             frais_detail="", n_cubes="", raie_limitante="raies non séparables",
                                             R_par_raie="", n_pas="", images_par_cube="", cadence_hz="",
                                             notes="[SII] 6716 et 6731 dans le même filtre", n_pointes=npt,
                                             pose_totale_h="", frais_totaux_h="", temps_total_h="", duree_ans=""))
                            continue
                        ovh = r["n_filters"] * spec["overhead_per_filter_s"] + COMMON["pointing_overhead_s"]
                        rows.append(dict(base, F2="1", t_pose_pointe_s=r["T"], frais_pointe_s=ovh,
                                         frais_detail=f"{r['n_filters']} filtres x {spec['overhead_per_filter_s']} s, pointage {COMMON['pointing_overhead_s']} s",
                                         n_cubes=r["n_filters"], raie_limitante=LABEL.get(r["lim"], r["lim"]),
                                         R_par_raie="", n_pas="", images_par_cube="", cadence_hz="",
                                         notes="hors bande 30 nm" if n.get("continuum") else "",
                                         n_pointes=npt, pose_totale_h=npt * r["T"] / 3600,
                                         frais_totaux_h=npt * ovh / 3600,
                                         temps_total_h=npt * (r["T"] + ovh) / 3600, duree_ans=""))
                        print(f"{vname:7s} {nk:7s} {etag:5s} dragonfly      T={r['T']:10.0f} s", flush=True)
    write_outputs(rows)


# ======================================================================
# Sorties
# ======================================================================
def fmt(v):
    return f"{v:.4g}" if isinstance(v, float) else v


def write_outputs(rows):
    with open(OUT / "niches_v2.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        for r in rows:
            w.writerow({k: fmt(v) for k, v in r.items()})
    # rapports compact 4×B / SITELLE CCD et / LVM (meilleur F² de chaque instrument)
    best = {}
    for r in rows:
        if r["temps_total_h"] == "":
            continue
        k = (r["variant"], r["niche"], r["element"], r["key"])
        best[k] = min(best.get(k, np.inf), r["temps_total_h"])
    out = []
    for (v, ni, el, key), t in best.items():
        if key != "compact4":
            continue
        row = dict(variant=v, niche=ni, element=el, compact4_h=fmt(t))
        for ref in ("sitelle_ccd", "lvm"):
            tr = best.get((v, ni, el, ref))
            row[f"{ref}_h"] = fmt(tr) if tr else ""
            row[f"compact4_sur_{ref}"] = f"{t / tr:.3g}" if tr else ""
        out.append(row)
    with open(OUT / "rapports_v2.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    figures(rows)
    print("->", OUT)


def figures(rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    STYLE = [("sitelle_ccd", "#2a78d6", "s"), ("sitelle_emccd", "#eb6834", "D"),
             ("thesee12", "#1baf7a", "^"), ("thesee6", "#eda100", "v"),
             ("compact", "#e87ba4", "o"), ("compact4", "#008300", "*"),
             ("lvm", "#6250d6", "h"), ("dragonfly", "#e34948", "P")]
    labels = {r["key"]: r["instrument"] for r in rows}
    for v in dict.fromkeys(r["variant"] for r in rows):
        rv = [r for r in rows if r["variant"] == v]
        niches = list(dict.fromkeys(r["niche"] for r in rv))
        vals = [r["temps_total_h"] for r in rv if r["temps_total_h"] != ""]
        xlim = (10 ** np.floor(np.log10(min(vals))), 10 ** np.ceil(np.log10(max(vals)) + 0.3))
        fig, axes = plt.subplots(1, 2, figsize=(13, 1.0 * len(niches) + 1.6), sharey=True)
        offs = np.linspace(-0.32, 0.32, len(STYLE))
        for ax, etag in zip(axes, ("3″", "35.3″")):
            for iy, ni in enumerate(niches):
                y0 = len(niches) - 1 - iy
                if iy % 2 == 0:
                    ax.axhspan(y0 - .5, y0 + .5, color="#f6f6f4", lw=0, zorder=0)
                for (key, col, mk), dy in zip(STYLE, offs):
                    for r in rv:
                        if r["niche"] != ni or r["key"] != key or r["element"] != etag:
                            continue
                        if r["temps_total_h"] == "":
                            continue
                        filled = r["F2"] == "1"
                        ax.plot(r["temps_total_h"], y0 + dy, mk, ms=11 if mk == "*" else 8,
                                mfc=col if filled else "white", mec="white" if filled else col,
                                mew=0.8 if filled else 1.6, zorder=3)
            ax.axvline(8, color="#6b6b6b", lw=.8, ls=":")
            ax.set_xscale("log"); ax.set_xlim(*xlim); ax.set_ylim(-.5, len(niches) - .5)
            ax.grid(axis="x", color="#e6e6e6"); ax.set_title(f"Élément de {etag.replace('.', ',')}", loc="left")
            ax.set_xlabel("Temps total, SNR ≥ 5 sur chaque raie forte (h)")
            for s in ("top", "right"):
                ax.spines[s].set_visible(False)
        axes[0].set_yticks(range(len(niches))); axes[0].set_yticklabels(niches[::-1])
        hd = [Line2D([], [], ls="", marker=mk, ms=11 if mk == "*" else 8, mfc=col, mec="white",
                     label=labels.get(key, key)) for key, col, mk in STYLE if key in labels]
        hd += [Line2D([], [], ls="", marker="o", ms=8, mfc="#888", mec="white", label="plein : F² = 1"),
               Line2D([], [], ls="", marker="o", ms=8, mfc="white", mec="#888", mew=1.6, label="vide : F² = 2")]
        fig.legend(handles=hd, loc="lower center", ncol=5, fontsize=8.5, frameon=False)
        var = RUN["variants"][v]
        fig.suptitle(f"Comparatif révisé, variante « {v} » : ciel {var['sky']}, mesure {var['measure']}, "
                     f"[SII] {var['sii']}, raies {var['lines']}", x=0.01, ha="left")
        fig.tight_layout(rect=(0, 0.12, 1, 0.95))
        for ext in ("png", "pdf"):
            fig.savefig(OUT / f"niches_v2_{v}.{ext}", dpi=170 if ext == "png" else None)
        plt.close(fig)


if __name__ == "__main__":
    main()
