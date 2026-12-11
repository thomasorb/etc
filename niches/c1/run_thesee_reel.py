#!/usr/bin/env python3
"""
THÉSÉE réel (caméras Nüvü HNü 1024 alpha et gamma) face à SITELLE (CFHT),
sur les niches du plan de recherche (niches/c1, v4/v5).

    python niches/c1/run_thesee_reel.py [--quick]

Configurations (THÉSÉE : 1,764 m², transmission 0,35, EM 0,90, pixel 0,7″,
2 sorties, R(Hα) = 3500, élément 3″ = 4x4 pixels, binning logiciel) :
  - continu, EMCCD amplifié (F² = 2), ≤ 16,7 im/s ;
  - continu, comptage de photons, ≤ 16,7 im/s ;
  - continu, CCD classique (canal conventionnel 100 kHz : 3 e⁻, lecture
    pleine trame 1024² / 100 kHz = 10,49 s -> ≥ 10,49 s par échantillon) ;
  - step-scan, CCD classique, frais par pas = max(lecture 10,49 s, 5 s) ;
  pour alpha (obscurité 7e-5 e⁻/px/s) et gamma (0,002), CIC 0,0015 (fiche).
  Continu : filtre double réel THÉSÉE SN2+SN3 (filter_SN23.hdf5, profil
  normalisé à son maximum) ; un même cube sert les niches rouge et verte.
  Step-scan : moitié SN3 (ordre 8, R(Hα)=3500) ou SN2 (ordre 6, R=1000 à
  [OIII], comme SITELLE dans le plan).
  Ciel « OMM référence » (v5) : raies OH inchangées, continu x1,41 (rouge),
  x1,6 (vert) ; extinction k = 0,15 / 0,22 à X = 1,3. A_V comme v4/v5
  (0 pour les cubes rouges).
  SITELLE (CFHT, 8,2 m², ciel « sombre ») : exactement v4 (run_c1_v4.sitelle_spec,
  v3.t_point, 4,1 s/pas, 3,5 e⁻).
Frais par pointé : 120 s + 120 s de laser par cube (comme le plan).
Sorties : niches/c1/reel/ (CSV + figure).
"""
import argparse, contextlib, csv, io, json, sys, time, warnings
from pathlib import Path
import numpy as np
import astropy.units as u

HERE = Path(__file__).resolve().parent
OUT = HERE / "reel"
OUT.mkdir(exist_ok=True)
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parent)); sys.path.insert(0, str(HERE.parent.parent))
import compare_niches_v2 as cv  # noqa: E402
import run_c1_v2 as v2  # noqa: E402
import run_c1_v3 as v3  # noqa: E402
import run_c1_v4 as v4  # noqa: E402
import run_c1_v5 as v5  # noqa: E402
from etc.detector import Detector  # noqa: E402
from etc.fts_modes import ScanningInterferometer, r_halpha_for  # noqa: E402
from etc.telescope import Telescope  # noqa: E402
from etc.snr import line_snr_fit  # noqa: E402
from etc.sky import SkySpectrum  # noqa: E402
from etc.common import crop_to_bandwidth  # noqa: E402
from etc import sitelle  # noqa: E402

import os
FILTER_H5 = Path(os.environ.get("THESEE_FILTER", str(Path(__file__).resolve().parents[4] / "Instrumentation" / "THÉSÉE" / "filter_SN23.hdf5")))
READ_100K = 1024 * 1024 / 100e3          # s, lecture pleine trame au canal conventionnel
STAB = 5.0                                # s, stabilisation par pas
RN_CONV = 3.0                             # e⁻ à 100 kHz (fiche)
CAMS = {"alpha": dict(dark=7e-5, cic=0.0015), "gamma": dict(dark=0.002, cic=0.0015)}
TH = dict(area=1.764, thr=0.35, me=0.90, pix=0.70, cameras=2, R=3500.0, zpd=0.2, field=12.0, h_year=280.0)
K_OMM, X_OMM = {"red": 0.15, "blue": 0.22}, 1.3
K_CONT = {"red": 1.41, "blue": 1.6}
BANDS = {"SN23": (4783.0, 6862.0), "SN3": (6465.0, 6862.0), "SN2": (4783.0, 5156.0)}
TEL = Telescope(collecting_area=TH["area"] * u.m**2)
OS_CONT = {"em": 4, "pc": 4, "ccd": 1}   # suréchantillonnage du pas de Nyquist en continu


def filter_curve(lam_AA):
    import h5py
    with h5py.File(FILTER_H5, "r") as f:
        sig, t = np.array(f["axis"]), np.array(f["data"])
    t = t / t.max()
    return np.interp(lam_AA, 1e8 / sig[::-1], t[::-1], left=0, right=0)


def omm_sky_full():
    with contextlib.redirect_stdout(io.StringIO()), warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = SkySpectrum.dark()
        lines = s.components["airglow_lines"]
        lam = s.wavelength.to_value(u.AA)
        fac = np.where(lam > 5800, K_CONT["red"], K_CONT["blue"])
        s = s._clone(flux=lines + fac * (s.flux - lines)).to_energy_flux()
    return crop_to_bandwidth(s, (4600 * u.AA, 7000 * u.AA))


def observed_omm(n):
    """Rapports observés à l'OMM : A_V différentiel (0 pour un cube rouge, comme v5)
    et extinction atmosphérique par raie (k rouge ou vert selon λ)."""
    av = 0.0 if n["cube"] == "rouge" else n["A_V"]
    kha = v4.ccm89(v4.LAM_KEY["Ha"])
    r = {}
    for k, v in n["ratios"].items():
        lam = v4.LAM_KEY[k]
        katm = K_OMM["red" if lam > 5800 else "blue"]
        r[k] = v * 10 ** (-0.4 * av * (v4.ccm89(lam) - kha)) * 10 ** (-0.4 * katm * X_OMM)
    return dict(n, ratios=r)


def criteria(n):
    variant, crit, band = v4.setup(n)
    sel = {k: [l for l, _ in cv.LINE_COMPONENTS[k]] for k in crit}
    return variant, sel, band


# ----------------------------------------------------------------------
def thesee_instrument(cam, mode, scan, band, n_steps_hint=None):
    nb, pix = cv.element_pixels(3.0, TH["pix"])
    if mode == "ccd":
        det = Detector(bias_noise=RN_CONV * u.electron, dark_current=CAMS[cam]["dark"] * u.electron / u.s)
    else:
        det = Detector.hnu1024(cam, gain=5000, photon_counting=(mode == "pc"))
        det = Detector(bias_noise=det.bias_noise, dark_current=CAMS[cam]["dark"] * u.electron / u.s,
                       cic=CAMS[cam]["cic"], frame_time=det.frame_time, emccd_gain=5000,
                       photon_counting=(mode == "pc"))
    kw = dict(throughput=TH["thr"], modulation_efficiency=TH["me"], pixel_size=pix * u.arcsec, binning=nb,
              detector=det, zpd_fraction=TH["zpd"], oversample=cv.OS, cameras=TH["cameras"],
              bandwidth=(BANDS[band][0] * u.AA, BANDS[band][1] * u.AA), fps_max=16.7)
    if scan == "cont":
        kw.update(R_halpha=TH["R"], order=0, scan_mode="continuous", scan_oversampling=OS_CONT[mode],
                  frame_policy="per_step" if mode == "ccd" else "optimal")
    else:
        if band == "SN3":
            kw.update(R_halpha=TH["R"], order=8)
        else:
            kw.update(R_halpha=r_halpha_for(1000, 5006.84 * u.AA), order=6)
        kw.update(frame_policy="per_step", overhead_per_step=max(READ_100K, STAB) * u.s)
    return ScanningInterferometer(**kw), nb


def thesee_cube(cam, mode, scan, n):
    variant, sel, band_n = criteria(n)
    band = "SN23" if scan == "cont" else ("SN3" if band_n == "red" else "SN2")
    nn = observed_omm(n)
    sky = SKY_FULL if scan == "cont" else v5.sky_for("OMM référence", band_n)
    sc = cv.Scene(nn, sky)
    lam = sky.wavelength.to_value(u.AA)
    tf = filter_curve(lam)
    if scan == "step":
        tf = tf * ((lam > 5800) if band == "SN3" else (lam < 5800))
    app = lambda s: crop_to_bandwidth(sitelle.apply_transmission(s, tf), (BANDS[band][0] * u.AA, BANDS[band][1] * u.AA))
    scene = app(sc.full)
    comps = {k: app(v) for k, v in sc.comp.items()}
    ins, nb = thesee_instrument(cam, mode, scan, band)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        tpl1 = {k: ins.observe(v, TEL, 1 * u.s).flux.value for k, v in comps.items()}
        e_det = float(ins.detected_spectrum(scene, TEL, 1 * u.s).flux.value.sum())
    eta = ins.detector.detection_efficiency
    r_cam = e_det / eta / TH["cameras"] / nb**2               # photo-e⁻/s/pixel natif/caméra
    fw = lambda l: ins.fwhm_at(l * u.AA).to_value(u.AA)
    ovh_step = ins.overhead_per_step.to_value(u.s)
    nst = ins.n_steps
    flags = set()

    def snr(T_on):
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            obs = ins.observe(scene, TEL, T_on * u.s)
        out = {}
        for name, lams in sel.items():
            tp = [obs._clone(flux=tpl1[round(l, 2)] * T_on * u.electron) for l in lams]
            out[name] = line_snr_fit(obs, tp, [fw(l) for l in lams])
        lim = min(out, key=out.get)
        return out[lim], lim, obs.meta["frames"], [str(x.message) for x in w]

    T, (s5, lim, fr, msgs) = cv.solve_time(lambda t: snr(t)[:3] + (None,) if False else snr(t))
    # cadence minimale de la caméra (balayage continu)
    if scan == "cont":
        t_frame_min = READ_100K if mode == "ccd" else 1 / 16.7
        t_min = nst * t_frame_min
        if T < t_min:
            flags.add(f"pose portée au minimum de lecture ({t_min / 3600:.2g} h)")
            T = t_min
        s5, lim, fr, msgs = snr(T)
    for m in msgs:
        if "fps_max" in m or "pc_lambda_max" in m or "comptage" in m:
            flags.add(m.split(":")[0][:40] if "comptage" in m else "cadence > fps_max")
    t_step = T / nst
    if scan == "cont":
        frame_t = fr["frame_time_s"]
    else:
        frame_t = t_step
    frais = v3.POINTING_S + v3.LASER_S + nst * ovh_step
    return dict(pose_s=T, frais_s=frais, total_s=T + frais, snr_lim=s5, lim=cv.LABEL.get(lim, lim),
                n_pas=nst, t_ech_s=t_step, t_trame_s=frame_t, cadence_hz=1 / frame_t,
                e_s_pix=r_cam, e_trame_pix=r_cam * frame_t,
                e_s_pix_ciel=None, flags="; ".join(sorted(flags)), band=band)


def sitelle_cube(n):
    variant, crit, band = v4.setup(n)
    nn = v4.observed(n, "sombre", 0.0 if n["cube"] == "rouge" else None)
    sc = cv.Scene(nn, v3.site_sky("sombre", band))
    spec = v4.sitelle_spec(8.2)
    r = v3.t_point(spec, nn, sc, variant, crit)
    # flux moyen : électrons détectés par pixel natif SITELLE (0,32″) et par caméra
    (fname, sel_all, scene, comps, lw, kw), = [cb for cb in cv.fts_cubes(spec, nn, variant, sc)
                                              if any(k in crit for k in cb[1])]
    ins = ScanningInterferometer(pixel_size=0.32 * u.arcsec, binning=1, detector=cv.make_detector(spec),
                                 zpd_fraction=0.2, oversample=cv.OS, cameras=2, **kw)
    tel = Telescope(collecting_area=8.2 * u.m**2)
    e = float(ins.detected_spectrum(scene, tel, 1 * u.s).flux.value.sum()) / 2
    nst = int(str(r["n_pas"]).split()[0])
    t_step = r["pose_s"] / nst
    return dict(pose_s=r["pose_s"], frais_s=r["frais_s"], total_s=r["total_s"], snr_lim=5.0, lim=r["lim"],
                n_pas=nst, t_ech_s=t_step, t_trame_s=t_step, cadence_hz=1 / t_step, e_s_pix=e,
                e_trame_pix=e * t_step, e_s_pix_ciel=None, flags=r["notes"], band=fname)


CONFIGS = [(f"THÉSÉE {cam} — {lab}", cam, mode, scan)
           for cam in ("alpha", "gamma")
           for lab, mode, scan in (("continu EMCCD", "em", "cont"), ("continu comptage", "pc", "cont"),
                                   ("continu CCD classique", "ccd", "cont"), ("step-scan CCD classique", "ccd", "step"))]
CONFIGS.append(("SITELLE (CFHT)", None, None, None))


def niches(quick=False):
    d = dict(v4.NICHES)
    d["m31pn"] = v5.pn_niche(24.0, "OMM")       # PSF OMM 1,8″ (SITELLE : recalculée plus bas)
    if quick:
        d = {k: d[k] for k in ("w4w5", "cyg_v")}
    return d


def main():
    global SKY_FULL
    ap = argparse.ArgumentParser(); ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    SKY_FULL = omm_sky_full()
    rows = []
    t0 = time.time()
    for nk, n in niches(args.quick).items():
        for label, cam, mode, scan in CONFIGS:
            if cam is None:
                nn = v5.pn_niche(24.0, "sombre") if nk == "m31pn" else n
                r = sitelle_cube(nn)
                field, hy = 11.0, 160.0
            else:
                r = thesee_cube(cam, mode, scan, n)
                field, hy = TH["field"], TH["h_year"]
            nf = v2.n_fields(n["area_deg2"], field)
            row = dict(niche_key=nk, niche=n["name"], config=label, camera=cam or "CCD SITELLE",
                       mode=mode or "ccd", balayage=scan or "step", champ_arcmin=field, heures_par_an=hy,
                       n_champs=nf, t_point_h=r["total_s"] / 3600, pose_h=r["pose_s"] / 3600,
                       frais_h=r["frais_s"] / 3600, total_h=r["total_s"] * nf / 3600,
                       duree_ans=r["total_s"] * nf / 3600 / hy, **{k: r[k] for k in
                       ("lim", "n_pas", "t_ech_s", "t_trame_s", "cadence_hz", "e_s_pix", "e_trame_pix", "flags", "band")})
            rows.append(row)
            print(f"{nk:7s} {label:38s} t_point={row['t_point_h']:8.3f} h  durée={row['duree_ans']:8.3g} ans  "
                  f"lim={row['lim']}  n={row['n_pas']}  trame={row['t_trame_s']:.3g}s  "
                  f"flux={row['e_s_pix']:.3g} e/s/px  {row['flags']}  [{time.time() - t0:.0f}s]", flush=True)
    with open(OUT / "thesee_reel_detail.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{v:.5g}" if isinstance(v, float) else v) for k, v in r.items()})
    print("->", OUT)


if __name__ == "__main__":
    main()
