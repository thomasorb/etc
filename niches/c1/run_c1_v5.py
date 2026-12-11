"""
Concept C1, version 5 : balayage continu, EMCCD en comptage de photons,
suréchantillonnage libre (s >= 2), découpage en nuits (éphémérides OMM).

    python niches/c1/run_c1_v5.py [--quick]

Réutilise run_c1_v2/v3/v4/v4_omm et compare_niches_v2. Cœur de l'ETC
inchangé ; nouveaux modules utilisés : etc.emccd (FramedEMCCD),
etc.ephemeris (Ephemeris), mode scan_mode='continuous' d'Interferometer.
Sorties dans niches/c1/v5/ (voir ECARTS_C1.md, section v5).
"""

import argparse
import contextlib
import csv
import io
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import astropy.units as u
from astropy.coordinates import SkyCoord

HERE = Path(__file__).resolve().parent
OUT = HERE / "v5"
OUT.mkdir(exist_ok=True)
V4 = HERE / "v4"
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
import compare_niches_v2 as cv  # noqa: E402
import run_c1_v2 as v2  # noqa: E402
import run_c1_v3 as v3  # noqa: E402
import run_c1_v4 as v4  # noqa: E402
import run_c1_v4_omm as om  # noqa: E402
from etc.emccd import FramedEMCCD, pc_efficiency, coincidence_factor  # noqa: E402
from etc.ephemeris import Ephemeris, MoonConstraint, Site, Visibility  # noqa: E402
from etc.fts_modes import ScanningInterferometer, resolution_table  # noqa: E402
from etc.sky import SkySpectrum  # noqa: E402
from etc.common import crop_to_bandwidth  # noqa: E402
from etc.snr import line_snr_fit  # noqa: E402
from etc.telescope import Telescope  # noqa: E402

# ----------------------------------------------------------------------
# Paramètres v5
# ----------------------------------------------------------------------
POL_REF = dict(fps_max=16.7, cic=0.002, dark=0.0004, eta=0.91, x_target=0.07,
               s_stock=4.0, s_min=2.0, tcube_cap_h=None, x_min_stock=None)
FRAIS_NUIT_S = v2.POINTING_S + v2.LASER_S                     # 120 + 120 s par nuit
H_YEAR = {"THESEE": 280.0, "C1_x1_OMM": 600.0, "C1_x1_sombre": 800.0, "SITELLE": 160.0}
F_CLAIR = (0.3, 0.4, 0.5)
LARGE_PROG_NUITS = 20
PN_MAGS = np.arange(22.0, 26.01, 0.5)
SKY_CASES = {"OMM référence": {"red": 1.41, "blue": 1.6}, "OMM zénith": {"red": 1.17, "blue": 1.29}}
K_OMM, AIRMASS_OMM = {"red": 0.15, "blue": 0.22}, 1.3

TARGETS = {  # J2000 (demande v5)
    "Cygnus Loop": "20h51m00s +30d40m00s", "W4/W5": "2h45m00s +61d00m00s",
    "NGC 6888": "20h12m07s +38d21m00s", "M33": "1h33m51s +30d39m00s",
    "NGC 891": "2h22m33s +42d21m00s", "Virgo (NGC 4569)": "12h36m50s +13d10m00s",
    "M31 (halo)": "0h42m44s +41d16m00s"}
NICHE_TARGET = {"cygnus": "Cygnus Loop", "cyg_v": "Cygnus Loop", "w4w5": "W4/W5", "w4w5_v": "W4/W5",
                "n6888": "NGC 6888", "m33": "M33", "m33_v": "M33", "n891": "NGC 891",
                "virgo": "Virgo (NGC 4569)", "m31pn": "M31 (halo)"}

# instruments v5 : (clé, nom CSV, instrument EM, site, ciel, variante, spec)
C1N, C1O = v3.c1_spec("nominale"), v3.c1_spec("optimisée")
TH = v2.thesee_spec()
INSTRUMENTS = [
    ("C1_sombre_nom", "C1_x1", "C1", "sombre", "sombre", "nominale", C1N),
    ("C1_sombre_opt", "C1_x1", "C1", "sombre", "sombre", "optimisée", C1O),
    ("C1_OMM_ref", "C1_x1", "C1", "OMM référence", "OMM référence", "nominale", C1N),
    ("C1_OMM_zen", "C1_x1", "C1", "OMM zénith", "OMM zénith", "nominale", C1N),
    ("TH_OMM_ref", "THESEE", "THESEE", "OMM référence", "OMM référence", "globale 0,35", TH),
    ("TH_OMM_zen", "THESEE", "THESEE", "OMM zénith", "OMM zénith", "globale 0,35", TH),
]
EM_REF = {"C1_sombre_nom", "TH_OMM_ref"}          # colonne de référence en mode amplifié
VARIANTS = {  # nom -> modifications de POL_REF
    "fps 8,6": dict(fps_max=8.6, cic=0.0015),
    "T_cube <= 4 h": dict(tcube_cap_h=4.0),
    "x_cible 0,03": dict(x_target=0.03),
    "x_cible 0,15": dict(x_target=0.15),
    "s_stock visé (x >= 0,05)": dict(x_min_stock=0.05),   # hors demande : cadence relevée si s < s_stock
}
VAR_NICHES, VAR_INST = ["cygnus", "w4w5", "m33", "cyg_v"], ["C1_sombre_nom", "TH_OMM_ref"]


# ----------------------------------------------------------------------
# Ciel et scènes (identiques à la v4)
# ----------------------------------------------------------------------
SKIES = {}


def sky_for(skyname, band):
    key = (skyname, band)
    if key not in SKIES:
        if skyname == "sombre":
            SKIES[key] = v3.site_sky("sombre", band)
        else:
            with contextlib.redirect_stdout(io.StringIO()), warnings.catch_warnings():
                warnings.simplefilter("ignore")
                s = SkySpectrum.dark()
                lines = s.components["airglow_lines"]
                s = s._clone(flux=lines + SKY_CASES[skyname][band] * (s.flux - lines)).to_energy_flux()
            lo, hi = v3.CROPS[band]
            SKIES[key] = crop_to_bandwidth(s, (lo * u.AA, hi * u.AA))
    return SKIES[key]


def observed(n, skyname, band):
    if skyname == "sombre":
        return v4.observed(n, "sombre", 0.0 if n["cube"] == "rouge" else None)
    av = 0.0 if n["cube"] == "rouge" else n["A_V"]
    kha = v4.ccm89(v4.LAM_KEY["Ha"])
    atm = 10 ** (-0.4 * K_OMM[band] * AIRMASS_OMM)
    return dict(n, ratios={k: v * 10 ** (-0.4 * av * (v4.ccm89(v4.LAM_KEY[k]) - kha)) * atm
                           for k, v in n["ratios"].items()})


def pn_niche(m, site):
    n = v4.pn_niche(float(m))
    psf = om.psf_fraction(om.SEEING["sombre" if site == "sombre" else "OMM"])
    return dict(n, Ha_R=n["Ha_R"] * psf, psf=psf, m5007=float(m))


# ----------------------------------------------------------------------
# Cube en balayage continu
# ----------------------------------------------------------------------
def cube_v5(spec, n, skyname, pol, t_vis_h, mode="pc"):
    variant, crit, band = v4.setup(n)
    assert variant["measure"] == "fisher"
    nn = observed(n, skyname, band)
    sc = cv.Scene(nn, sky_for(skyname, band))
    (fname, sel_all, scene, comps, lw, kw), = cv.fts_cubes(spec, nn, variant, sc)
    sel = {k: v for k, v in sel_all.items() if k in crit}
    meas = {k: v for k, v in sel_all.items() if k in n.get("mesure", [])}
    nb, pix = cv.element_pixels(3.0, spec["pixel_arcsec"])
    ppe = (pix / spec["pixel_arcsec"]) ** 2
    tel = Telescope(collecting_area=spec["area_m2"] * u.m**2)
    common = dict(pixel_size=pix * u.arcsec, binning=nb, zpd_fraction=spec.get("zpd_fraction", 0.2),
                  oversample=cv.OS, cameras=spec["cameras"], frame_policy="detector", **kw)
    det_of = lambda f: FramedEMCCD.hnu1024(mode, fps=f, cic=pol["cic"], dark=pol["dark"],
                                           eta=pol["eta"], pixels_per_element=ppe)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ins_nyq = ScanningInterferometer(detector=det_of(1.0), **common)
        n_nyq = ins_nyq.n_steps
        e_det = float(ins_nyq.detected_spectrum(scene, tel, 1 * u.s).flux.value.sum())
    r_cam = e_det / pol["eta"] / spec["cameras"] / nb**2 / ppe      # photo-e/s/pixel natif/caméra
    fw_cache = {}

    def build(f, k):
        key = (round(f, 9), round(k, 9))
        if key not in fw_cache:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                ins = ScanningInterferometer(detector=det_of(f), scan_mode="continuous",
                                             scan_oversampling=k, **common)
                tpl = {l: ins.observe(v, tel, 1 * u.s).flux.value for l, v in comps.items()}
            fw_cache[key] = (ins, tpl)
        return fw_cache[key]

    def snr_at(ins, tpl, T, which):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            obs = ins.observe(scene, tel, T * u.s)
        fw = lambda lam: ins.fwhm_at(lam * u.AA).to_value(u.AA)
        out = {}
        for name, lams in which.items():
            tp = [obs._clone(flux=tpl[round(l, 2)] * T * u.electron) for l in lams]
            out[name] = line_snr_fit(obs, tp, [fw(l) for l in lams])
        return out

    def solve(f, k):
        ins, tpl = build(f, k)

        def F(T):
            s = snr_at(ins, tpl, T, sel)
            lim = min(s, key=s.get)
            return s[lim], lim, {}
        T, (_, lim, _) = cv.solve_time(F)
        return T, lim

    fmax, xt, s_min = pol["fps_max"], pol["x_target"], pol["s_min"]
    cap_h = min(t_vis_h, pol["tcube_cap_h"] or np.inf)
    flags = set()
    f, k = min(r_cam / xt, fmax), pol["s_stock"]
    T, lim = solve(f, k)
    for _ in range(8):
        n_n = max(1, int(np.ceil(T / (cap_h * 3600) - 1e-9)))
        tc = T / n_n
        f_new, tc_min, fl = r_cam / xt, None, set()
        if f_new > fmax:
            fl.add("fps_depasse (flux : f = f_max, x > cible)")
            f_new = fmax
        s = f_new * tc / n_nyq
        if pol["x_min_stock"] and s < pol["s_stock"]:
            f_new = max(f_new, min(pol["s_stock"] * n_nyq / tc, r_cam / pol["x_min_stock"], fmax))
            s = f_new * tc / n_nyq
        if s < s_min:
            f_new = s_min * n_nyq / tc
            if f_new > fmax:
                fl.add("fps_depasse (cube court : porté au cube minimal)")
                f_new = fmax
                tc_min = s_min * n_nyq / fmax
            s = f_new * max(tc, tc_min or 0) / n_nyq
        k_new = min(s, pol["s_stock"])
        if abs(f_new / f - 1) < 1e-4 and abs(k_new / k - 1) < 1e-4:
            break
        f, k = f_new, k_new
        T, lim = solve(f, k)
    flags |= fl
    pose_solved = T
    pose = max(T, (tc_min or 0) * n_n) if tc_min else T
    tc = pose / n_n
    if tc > t_vis_h * 3600 * (1 + 1e-9):
        flags.add("nuit_depassee")
    ins, tpl = build(f, k)
    x = r_cam / f
    m = pol["eta"] * x + pol["cic"] + pol["dark"] / f
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sig = ins.make_interferogram(scene, tel, pose * u.s).signal.value
    zpd_ratio = float(sig.max() / sig.mean())
    if x > 0.1:
        flags.add("x_trame > 0,1")
    if x * zpd_ratio > 0.3:
        flags.add("ZPD")
    step_cm = ins.sampling[1].to_value(u.cm)
    em_c = {cv.LABEL.get(k_, k_): float(np.sinc(1e8 / lams[0] * step_cm))
            for k_, lams in {**sel_all}.items()}
    extra = {}
    for kk, lams in meas.items():
        extra = dict(raie_mesuree=cv.LABEL[kk], snr_raie_mesuree=snr_at(ins, tpl, pose, {kk: lams})[kk])
    lines_R = {cv.LABEL.get(k_, k_): lams[0] * u.AA for k_, lams in sel.items()}
    s_true = f * tc / n_nyq
    return dict(pose_s=pose, pose_resolue_s=pose_solved, lim=cv.LABEL.get(lim, lim), n_pas_nyquist=n_nyq,
                n_ech_stock=ins.n_steps, n_trames=f * tc, surechantillonnage_s=s_true, s_stock_eff=k,
                fps=f, t_trame_s=1 / f, T_cube_h=tc / 3600, N_nuits_par_pointe=n_n,
                e_s_pix_cam=r_cam + pol["dark"], x_trame=x, x_trame_ZPD=x * zpd_ratio, m_trame=m,
                eff_PC=float(pc_efficiency(x, pol["eta"], pol["cic"], pol["dark"] / f)) if mode == "pc" else 0.5,
                facteur_coinc=float(coincidence_factor(m)), ppe=ppe, nb=nb, pix=pix, r_cam=r_cam,
                em_continu=em_c, R=" ; ".join(f"{a}={b:.0f}" for a, b in resolution_table(ins, lines_R).items()),
                flags=flags, **extra)


# ----------------------------------------------------------------------
# Références v4 et décomposition du rapport
# ----------------------------------------------------------------------
def load_v4():
    ref = {}

    def add(path, f):
        for r in csv.DictReader(open(V4 / path, encoding="utf-8")):
            key = f(r)
            if key:
                m = r.get("m5007") or ""
                ref[key + (round(float(m), 1) if m else None,)] = r
    add("c1_v4_detail.csv", lambda r: (
        {"sombre": {"nominale": "C1_sombre_nom", "optimisée": "C1_sombre_opt"}}
        .get(r["site"], {}).get(r["variante_transmission"]) if r["instrument"] == "C1_x1" else
        {"SITELLE": "SITELLE", "SITELLE_CFHT": "SITELLE_CFHT"}.get(r["instrument"]),
        r["niche_key"]) if r["cas"] == "principal" and (
        r["instrument"] in ("SITELLE", "SITELLE_CFHT") or r["site"] == "sombre") else None)
    for k in list(ref):
        if k[0] is None:
            del ref[k]
    add("c1_v4_omm_detail.csv", lambda r: (
        {"C1_x1": "C1_OMM_ref", "THESEE": "TH_OMM_ref"}[r["instrument"]], r["niche_key"])
        if r["cas"] == "OMM 1re phase" else
        (("C1_sombre_nom" if r["instrument"] == "C1_x1" else "SITELLE"), r["niche_key"])
        if r["cas"] == "PN seeing" else None)
    add("c1_v4_omm_zenith_detail.csv", lambda r: (
        {"C1_x1": "C1_OMM_zen", "THESEE": "TH_OMM_zen"}[r["instrument"]], r["niche_key"]))
    return ref


def v4_eff(r4, d, spec):
    """Efficacité du comptage de la v4 (Detector.hnu1024 « gamma », cadence
    'optimal' : λ <= 0,1 par pixel de calcul, >= 1 image par pas, <= 16,7 i/s)."""
    eta, cic4, dk4 = 0.91, 0.0015, 0.002
    ts = float(r4["pose_s"]) / int(r4["n_pas"].split()[0])
    rate = eta * d["r_cam"] * d["ppe"]
    ft = max(min(ts, 0.1 / rate), 1 / 16.7)
    f4 = np.ceil(ts / ft - 1e-9) / ts
    x4 = d["r_cam"] * d["ppe"] / f4
    m4 = eta * (x4 + cic4 + dk4 / f4)
    return eta**2 * x4 / np.expm1(m4), f4, x4


# ----------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="2 niches, 1 instrument (test)")
    args = ap.parse_args()
    t0 = time.time()

    # ---------------- éphémérides
    print("éphémérides OMM 2031 ...", flush=True)
    eph = Ephemeris(Site.omm(), year=2031)
    VIS = {}
    eph_rows = []
    for tname, c in TARGETS.items():
        sc_ = SkyCoord(c)
        for case, moon in (("A", None), ("B", MoonConstraint())):
            for alt in (30, 40):
                v = eph.visibility(sc_, alt * u.deg, moon)
                VIS[(tname, case, alt)] = v
                tv, date = v.t_vis_max()
                eph_rows.append(dict(cible=tname, ad_dec=c, cas_lune=case, hauteur_min_deg=alt,
                                     T_vis_max_h=tv.value, date_T_vis_max=str(date),
                                     saison_2h=Visibility.season_label(v.season(2 * u.h)),
                                     heures_observables_an=v.hours_per_year().value,
                                     nuits_avec_2h=v.n_nights(2 * u.h),
                                     masse_air_min=v.min_airmass()))
    t_vis = {t: VIS[(t, "A", 30)].t_vis_max()[0].value for t in TARGETS}
    print({k: round(v, 2) for k, v in t_vis.items()}, f"({time.time() - t0:.0f} s)", flush=True)

    ref4 = load_v4()
    niches = dict(v4.NICHES)
    insts = INSTRUMENTS
    mags = PN_MAGS
    if args.quick:
        niches = {k: niches[k] for k in ("w4w5", "cyg_v")}
        insts = [INSTRUMENTS[0], INSTRUMENTS[4]]
        mags = [23.0]

    det = []

    def one(ik, nk, n, pol, cas, mode="pc"):
        _, name, inst, site, skyname, tvar, spec = next(x for x in INSTRUMENTS if x[0] == ik)
        tgt = NICHE_TARGET[nk]
        d = cube_v5(spec, n, skyname, pol, t_vis[tgt], mode)
        nf = v2.n_fields(n["area_deg2"], spec["field_arcmin"])
        frais = d["N_nuits_par_pointe"] * FRAIS_NUIT_S
        tp = d["pose_s"] + frais
        r4 = ref4.get((ik, nk, round(n["m5007"], 1) if "m5007" in n else None))
        row = dict(cas=cas, niche_key=nk, niche=n["name"], cube=n["cube"],
                   A_V=0.0 if n["cube"] == "rouge" else n["A_V"], instrument=name, inst_key=ik,
                   site=site, variante_transmission=tvar, champ_arcmin=spec["field_arcmin"], n_champs=nf,
                   raies_critere=", ".join(cv.LABEL[k] for k in v4.setup(n)[1]),
                   EM_raies_critere=v4.em_at(inst, v4.setup(n)[1], v3.PV_REF["M"]),
                   pose_s=d["pose_s"], frais_s=frais, total_s=tp, cubes="continu", lim=d["lim"],
                   mode="comptage (F²=1)" if mode == "pc" else "EM (F²=2)",
                   n_pas=d["n_pas_nyquist"], R=d["R"], m5007=n.get("m5007", ""),
                   psf_3arcsec=n.get("psf", ""), cible=tgt, T_vis_max_h=t_vis[tgt])
        for k_ in ("pose_resolue_s", "n_ech_stock", "n_trames", "surechantillonnage_s", "s_stock_eff",
                   "fps", "t_trame_s", "T_cube_h", "N_nuits_par_pointe", "e_s_pix_cam", "x_trame",
                   "x_trame_ZPD", "m_trame", "eff_PC", "facteur_coinc", "ppe"):
            row[k_] = d[k_]
        row["nuits_totales"] = d["N_nuits_par_pointe"] * nf
        for lab, e in d["em_continu"].items():
            row[f"EM_continu_{lab}"] = e
        for k_ in ("raie_mesuree", "snr_raie_mesuree"):
            if k_ in d:
                row[k_] = d[k_]
        fl = set(d["flags"])
        if row["nuits_totales"] > LARGE_PROG_NUITS:
            fl.add("large_programme")
        row["notes"] = ", ".join(sorted(fl))
        if r4 is not None and mode == "pc":
            row["t_point_v4_s"] = float(r4["total_s"])
            row["ratio_v5_v4"] = tp / float(r4["total_s"])
            row["ratio_pose_v5_v4"] = d["pose_s"] / float(r4["pose_s"])
            e4, f4, x4 = v4_eff(r4, d, spec)
            em_lim = d["em_continu"][d["lim"]]
            row.update(fps_v4=f4, x_v4_pixel_calcul=x4, eff_PC_v4=e4,
                       terme_EM=1 / em_lim**2, terme_comptage=e4 / row["eff_PC"],
                       terme_cube_min=d["pose_s"] / d["pose_resolue_s"])
            row["terme_residu"] = (d["pose_resolue_s"] / float(r4["pose_s"])
                                   / (row["terme_EM"] * row["terme_comptage"]))
            row["terme_frais"] = row["ratio_v5_v4"] / row["ratio_pose_v5_v4"]
        print(f"{cas:14s} {nk:7s} {str(n.get('m5007', '')):5s} {ik:14s} {mode} t={tp / 3600:9.3f} h "
              f"pose={d['pose_s'] / 3600:8.3f} f={d['fps']:5.2f} x={d['x_trame']:.3f} s={d['surechantillonnage_s']:6.1f} "
              f"k={d['s_stock_eff']:.2f} nuits={d['N_nuits_par_pointe']} r5/4={row.get('ratio_v5_v4', float('nan')):.3f} "
              f"{row['notes']} ({time.time() - t0:.0f} s)", flush=True)
        return row

    for ik, *_ in insts:
        for nk, n in niches.items():
            det.append(one(ik, nk, n, POL_REF, "principal"))
            if ik in EM_REF and not args.quick:
                det.append(one(ik, nk, n, POL_REF, "réf. mode EM", mode="em"))
        for m in mags:
            site = next(x for x in INSTRUMENTS if x[0] == ik)[3]
            det.append(one(ik, "m31pn", pn_niche(m, site), POL_REF, "principal"))
    if not args.quick:
        for vname, mod in VARIANTS.items():
            for ik in VAR_INST:
                if "x_min_stock" in mod:        # tous les cas où s < s_stock peut arriver
                    site = next(x for x in INSTRUMENTS if x[0] == ik)[3]
                    for nk in niches:
                        det.append(one(ik, nk, niches[nk], dict(POL_REF, **mod), vname))
                    for m in mags:
                        det.append(one(ik, "m31pn", pn_niche(m, site), dict(POL_REF, **mod), vname))
                    continue
                for nk in VAR_NICHES:
                    det.append(one(ik, nk, niches[nk], dict(POL_REF, **mod), vname))
    v4.write(OUT / ("c1_v5_detail_quick.csv" if args.quick else "c1_v5_detail.csv"), det)

    # ---------------- SITELLE (inchangé, référence pour ρ)
    sit = []
    if not args.quick:
        for case in v4.CASES[:2]:
            for nk, n in v4.NICHES.items():
                sit.append(v4.run(nk, n, case, cas="v5 contrôle"))
        for m in PN_MAGS:
            d = om.run("m31pn", om.pn_niche(m, "sombre"), *om.PN_SOMBRE[1][:5], "v5 contrôle", site="sombre")
            d["m5007"] = m
            sit.append(d)
        v4.write(OUT / "sitelle_v5_controle.csv", sit)

    # ---------------- éphémérides et calendrier
    v4.write(OUT / "ephemerides_OMM.csv", eph_rows)
    cal = []
    for r in det:
        if r["cas"] != "principal" or not r["site"].startswith("OMM"):
            continue
        tgt = r["cible"]
        tc = r["T_cube_h"]
        row = dict(niche=r["niche"], instrument=r["instrument"], site=r["site"], cible=tgt,
                   T_vis_max_h=r["T_vis_max_h"], T_cube_h=tc, N_nuits_par_pointe=r["N_nuits_par_pointe"],
                   n_champs=r["n_champs"], nuits_totales=r["nuits_totales"],
                   large_programme="oui" if r["nuits_totales"] > LARGE_PROG_NUITS else "")
        for case in ("A", "B"):
            vv = VIS[(tgt, case, 30)]
            nd = vv.n_nights(tc * u.h)
            row[f"N_nuits_dispo_{case}"] = nd
            for fc in F_CLAIR:
                row[f"annees_{case}_fclair{fc:g}"] = r["nuits_totales"] / (nd * fc) if nd else np.inf
        vv = VIS[(tgt, "A", 30)]
        # (i) cubes plafonnés à 4 h (pose inchangée à < 1 % près, voir variante T_cube <= 4 h)
        n4 = int(np.ceil(r["pose_s"] / 3600 / min(4.0, r["T_vis_max_h"]) - 1e-9))
        tc4 = r["pose_s"] / 3600 / n4
        nd4 = vv.n_nights(tc4 * u.h)
        row.update(T_cube_4h=tc4, nuits_totales_4h=n4 * r["n_champs"], N_nuits_dispo_A_4h=nd4)
        for fc in F_CLAIR:
            row[f"annees_A_4h_fclair{fc:g}"] = n4 * r["n_champs"] / (nd4 * fc) if nd4 else np.inf
        # (ii) heures demandées / heures observables par an (somme sur toutes les nuits)
        tot_h = (r["pose_s"] + r["N_nuits_par_pointe"] * FRAIS_NUIT_S) / 3600 * r["n_champs"]
        for case in ("A", "B"):
            for fc in F_CLAIR:
                row[f"annees_heures_obs_{case}_fclair{fc:g}"] = (
                    tot_h / (VIS[(tgt, case, 30)].hours_per_year().value * fc))
        row["N_nuits_dispo_A_40deg"] = VIS[(tgt, "A", 40)].n_nights(tc * u.h)
        hy = H_YEAR["THESEE" if r["instrument"] == "THESEE" else "C1_x1_OMM"]
        row["annees_heures_ETC"] = r["total_s"] / 3600 * r["n_champs"] / hy
        for fc in F_CLAIR:
            row[f"heures_par_an_implicites_A_fclair{fc:g}"] = (r["total_s"] / 3600 * r["n_champs"]
                                                               / row[f"annees_A_fclair{fc:g}"])
        X = vv.best_window_airmass(tc * u.h)
        band = "red" if r["cube"] == "rouge" else "blue"
        row["masse_air_moy_cube"] = X
        row["facteur_pose_masse_air"] = 10 ** (0.8 * K_OMM[band] * (X - AIRMASS_OMM))
        cal.append(row)
    v4.write(OUT / "calendrier_OMM.csv", cal)
    print("->", OUT, f"({time.time() - t0:.0f} s)")


if __name__ == "__main__":
    main()
