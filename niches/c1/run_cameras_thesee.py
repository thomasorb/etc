#!/usr/bin/env python3
"""
Comparatif des caméras pour THÉSÉE, chaque caméra dans sa meilleure configuration.

    python niches/c1/run_cameras_thesee.py --check          # vérifie l'API de l'ETC sur un cas
    python niches/c1/run_cameras_thesee.py --legacy         # reproduit run_thesee_reel.py (Nüvü, W4/W5)
    python niches/c1/run_cameras_thesee.py --quick          # W4/W5 seulement
    python niches/c1/run_cameras_thesee.py                  # complet
    options : --cams nuvu_hnu1024,andor_ikonl936  --scen sep,dbl,nsep,nmulti  --cic-par 0.5

Ce qui change par rapport à run_thesee_reel.py :
  - géométrie réelle : 27,7″/mm au plan focal, pixel natif = px_um × 27,7″/mm,
    champ = min(capteur, 12′) ;
  - binning sur la puce (CCD, EMCCD : une lecture, CIC série payée une fois)
    ou somme numérique (CMOS : n·RN), puis somme logicielle jusqu'à l'élément de 3″ ;
  - temps de lecture recalculé selon le binning et la vitesse de lecture ;
  - QE de chaque caméra (la transmission 0,35 de l'ETC inclut une QE de 0,90) ;
  - le filtre est un paramètre libre comme les autres :
      sep    : filtres SN3 et SN2 séparés (deux cubes, continu ou step-scan) ;
      dbl    : filtre double SN2+SN3 (un cube continu à l'ordre 0 pour le rouge et le vert) ;
      nsep   : filtres étroits séparés, rouge (Hα+[N II], [S II]) et vert (Hβ, [O III]) ;
      nmulti : un filtre étroit multibande (un cube continu pour les quatre bandes).
    Bandes étroites : groupe de raies ± (v + 0,5 nm), v = vitesse de la niche ;
    leur demi-largeur en km/s est écrite dans le rapport.
  - pour chaque caméra et chaque cible : t_pointé minimal sur tous les filtres, modes,
    binnings, vitesses de lecture et cadences permis.
Combinaison rouge + vert par cible : un cube (même configuration, max des deux temps)
avec dbl et nmulti ; deux cubes (chacun dans sa meilleure configuration, somme) sinon.
Sorties : niches/c1/cameras/ (CSV détaillé, CSV meilleur par caméra, figure, REPORT.md).
"""
import argparse, csv, sys, time, traceback, warnings
from pathlib import Path
import numpy as np
import astropy.units as u

HERE = Path(__file__).resolve().parent
OUT = HERE / "cameras"
OUT.mkdir(exist_ok=True)
sys.path.insert(0, str(HERE))
import run_thesee_reel as base  # noqa: E402  (importe aussi cv, v2, v4, v5, sitelle, etc.)
import camera_model as cm  # noqa: E402

cv, v2, v4, v5 = base.cv, base.v2, base.v4, base.v5
Detector, ScanningInterferometer, r_halpha_for = base.Detector, base.ScanningInterferometer, base.r_halpha_for
TEL, TH, BANDS, OS_CONT, STAB = base.TEL, base.TH, base.BANDS, base.OS_CONT, base.STAB
crop_to_bandwidth, sitelle, line_snr_fit = base.crop_to_bandwidth, base.sitelle, base.line_snr_fit

QE_REF = 0.90                     # QE incluse dans TH["thr"] = 0,35
ELEMENT = 3.0                     # ″, élément du critère SNR ≥ 5 (comme le plan)
C_KMS = 299792.458
GROUPS = {"Hb": (486.1, 0.0), "OIII": (498.0, 4.8), "HaNII": (656.6, 3.6), "SII": (672.4, 1.44)}
PAIRS = {"Cygnus Loop": ("cygnus", "cyg_v"), "W4/W5": ("w4w5", "w4w5_v"), "M33": ("m33", "m33_v"),
         "NGC 6888": ("n6888",), "NGC 891": ("n891",), "Virgo (NGC 4569)": ("virgo",),
         "Halo de M31 (PN)": ("m31pn",)}
SCEN = {"sep": "SN3 / SN2 séparés", "dbl": "SN2+SN3, un cube", "nsep": "étroits séparés",
        "nmulti": "étroit multibande, un cube", "best": "meilleur filtre"}
ONE_CUBE = {"dbl", "nmulti"}


# ----------------------------------------------------------------------
# Transmissions
# ----------------------------------------------------------------------
def narrow_curve(lam_AA, v_kms, red=True, green=True):
    t = np.zeros_like(lam_AA, dtype=float)
    groups = (["HaNII", "SII"] if red else []) + (["Hb", "OIII"] if green else [])
    for g in groups:
        lam, span = GROUPS[g]
        w = span + 2 * lam * v_kms / C_KMS + 1.0          # nm
        t[np.abs(lam_AA / 10 - lam) <= w / 2] = 1.0
    return t


def transmission(cam, scen, scan, part, lam_AA, n):
    """Courbe de transmission (relative, QE relative incluse) pour le cube d'une moitié."""
    qe = cm.qe_at(cam, lam_AA / 10) / QE_REF
    v = n.get("v_kms", 300.0)
    if scen in ("sep", "dbl"):
        tf = base.filter_curve(lam_AA)
        if scen == "sep":
            tf = tf * ((lam_AA > 5800) if part == "red" else (lam_AA < 5800))
    elif scen == "nsep":
        tf = narrow_curve(lam_AA, v, red=(part == "red"), green=(part != "red"))
    else:
        tf = narrow_curve(lam_AA, v)
    return tf * qe


def narrow_halfwidth_kms(v_kms):
    """Demi-largeur des bandes étroites autour de chaque groupe de raies, en km/s."""
    return {g: v_kms + 0.5 / lam * C_KMS for g, (lam, _) in GROUPS.items()}


# ----------------------------------------------------------------------
# Instrument
# ----------------------------------------------------------------------
def make_detector(sp, extra_dark=0.0):
    """Détecteur de l'ETC pour un super-pixel (toutes les grandeurs par super-pixel)."""
    dark = (sp.dark + extra_dark) * u.electron / u.s
    if sp.mode in ("pc", "em"):
        return Detector(bias_noise=sp.rn * u.electron, dark_current=dark, cic=sp.cic,
                        frame_time=(1 / sp.fps_max) * u.s, emccd_gain=5000,
                        photon_counting=(sp.mode == "pc"))
    return Detector(bias_noise=sp.rn * u.electron, dark_current=dark)


def make_instrument(cam, sp, scan, band, extra_dark=0.0):
    pix_super = cm.pixel_arcsec(cam) * sp.n
    m, pix = cv.element_pixels(ELEMENT, pix_super)         # somme logicielle jusqu'à ~3″
    kw = dict(throughput=TH["thr"], modulation_efficiency=TH["me"], pixel_size=pix * u.arcsec, binning=m,
              detector=make_detector(sp, extra_dark), zpd_fraction=TH["zpd"], oversample=cv.OS,
              cameras=TH["cameras"], bandwidth=(BANDS[band][0] * u.AA, BANDS[band][1] * u.AA),
              fps_max=sp.fps_max)
    if scan == "cont":
        mode_key = sp.mode if sp.mode in ("pc", "em") else "ccd"
        kw.update(R_halpha=TH["R"], order=0, scan_mode="continuous", scan_oversampling=OS_CONT[mode_key],
                  frame_policy="per_step" if sp.mode == "conv" else "optimal")
    else:
        if band == "SN3":
            kw.update(R_halpha=TH["R"], order=8)
        else:
            kw.update(R_halpha=r_halpha_for(1000, 5006.84 * u.AA), order=6)
        kw.update(frame_policy="per_step", overhead_per_step=max(sp.t_read, STAB) * u.s)
    return ScanningInterferometer(**kw), m


def scene_for(n, scan, band_n, cam, scen, part):
    """Scène et composantes vues à travers la transmission."""
    nn = base.observed_omm(n)
    band = "SN23" if scan == "cont" else ("SN3" if part == "red" else "SN2")
    sky = base.SKY_FULL if scan == "cont" else v5.sky_for("OMM référence", "red" if part == "red" else "blue")
    sc = cv.Scene(nn, sky)
    lam = sky.wavelength.to_value(u.AA)
    tf = transmission(cam, scen, scan, part, lam, n)
    app = lambda s: crop_to_bandwidth(sitelle.apply_transmission(s, tf),  # noqa: E731
                                      (BANDS[band][0] * u.AA, BANDS[band][1] * u.AA))
    return band, app(sc.full), {k: app(vv) for k, vv in sc.comp.items()}


# ----------------------------------------------------------------------
# Temps par cube
# ----------------------------------------------------------------------
def cube_time(cam, sp, scan, n, scen):
    variant, sel, band_n = base.criteria(n)
    part = "red" if band_n == "red" else "blue"
    band, scene, comps = scene_for(n, scan, band_n, cam, scen, part)
    extra = 0.0
    ins, m = make_instrument(cam, sp, scan, band, extra)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        tpl1 = {k: ins.observe(vv, TEL, 1 * u.s).flux.value for k, vv in comps.items()}
        e_det = float(ins.detected_spectrum(scene, TEL, 1 * u.s).flux.value.sum())
    eta = ins.detector.detection_efficiency
    r_sp = e_det / eta / TH["cameras"] / m ** 2                # photo-e-/s par super-pixel et par caméra
    fw = lambda l: ins.fwhm_at(l * u.AA).to_value(u.AA)       # noqa: E731
    nst = ins.n_steps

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

    T, (s5, lim, fr, msgs) = cv.solve_time(snr)
    flags = set()
    if scan == "cont":                                        # cadence minimale de la caméra
        t_min = nst * (sp.t_read if sp.mode == "conv" else 1 / sp.fps_max)
        if T < t_min:
            flags.add(f"pose minimale de lecture ({t_min / 3600:.2g} h)")
            T = t_min
            s5, lim, fr, msgs = snr(T)
    for msg in msgs:
        if "fps_max" in msg or "pc_lambda_max" in msg:
            flags.add("cadence > fps_max")
    t_step = T / nst
    frame_t = fr["frame_time_s"] if scan == "cont" else t_step
    frais = v2.POINTING_S + v2.LASER_S + (nst * max(sp.t_read, STAB) if scan == "step" else 0.0)
    return dict(pose_s=T, frais_s=frais, total_s=T + frais, lim=cv.LABEL.get(lim, lim), n_pas=nst,
                t_trame_s=frame_t, e_s_superpix=r_sp, e_trame_superpix=r_sp * frame_t,
                fond_autre_bande=extra, flags="; ".join(sorted(flags)), band=band)


# ----------------------------------------------------------------------
def run(cams, niches_d, scens, cic_par, log):
    rows = []
    t0 = time.time()
    for ck, cam in cams.items():
        fx, fy, f_eq = cm.field_arcmin(cam)
        for scen in scens:
            for nk, n in niches_d.items():
                for scan, sp in cm.configurations(cam, cic_par_frac=cic_par):
                    if scan == "step" and scen in ONE_CUBE:
                        continue
                    try:
                        r = cube_time(cam, sp, scan, n, scen)
                    except Exception as exc:          # une configuration impossible n'arrête pas le reste
                        log.write(f"{ck} {scen} {nk} {scan} {sp.label}: {exc!r}\n")
                        continue
                    rows.append(dict(camera=ck, label=cam["label"], scenario=scen, niche_key=nk,
                                     niche=n["name"], balayage=scan, mode=sp.mode, binning=sp.n,
                                     vitesse=sp.speed, pixel_arcsec=cm.pixel_arcsec(cam) * sp.n,
                                     t_lecture_s=sp.t_read, fps_max=sp.fps_max, champ_x=fx, champ_y=fy,
                                     champ_eq=f_eq, area_deg2=n["area_deg2"],
                                     t_point_h=r["total_s"] / 3600, pose_h=r["pose_s"] / 3600,
                                     frais_h=r["frais_s"] / 3600, **{k: r[k] for k in (
                                         "lim", "n_pas", "t_trame_s", "e_s_superpix", "e_trame_superpix",
                                         "fond_autre_bande", "flags", "band")}))
                print(f"{ck:20s} {scen} {nk:7s} [{time.time() - t0:5.0f} s]", flush=True)
    return rows


def best_per_target(rows, hours_per_year=TH["h_year"]):
    """Pour chaque caméra × scénario × cible : meilleure configuration et durée calendaire."""
    out = []
    keys = sorted({(r["camera"], r["scenario"]) for r in rows})
    for cam, scen in keys:
        R = [r for r in rows if r["camera"] == cam and r["scenario"] == scen]
        for tname, nks in PAIRS.items():
            best = None
            for scan in ("cont", "step"):
                if scan == "cont" and scen in ONE_CUBE:
                    # un seul cube sert le rouge et le vert : même configuration pour les deux,
                    # le critère le plus lent fixe la pose ; puis meilleure configuration
                    by_cfg = {}
                    for r in R:
                        if r["balayage"] == "cont" and r["niche_key"] in nks:
                            by_cfg.setdefault((r["mode"], r["binning"], r["vitesse"]), {})[r["niche_key"]] = r
                    full = [d for d in by_cfg.values() if len(d) == len(nks)]
                    if not full:
                        continue
                    d = min(full, key=lambda d: max(p["t_point_h"] for p in d.values()))
                    parts = [d[nk] for nk in nks]
                    t = max(p["t_point_h"] for p in parts)
                else:
                    # deux cubes (un par moitié), chacun dans sa meilleure configuration, chacun dans sa meilleure configuration
                    parts = []
                    for nk in nks:
                        c = [r for r in R if r["niche_key"] == nk and r["balayage"] == scan]
                        if not c:
                            break
                        parts.append(min(c, key=lambda r: r["t_point_h"]))
                    if len(parts) != len(nks):
                        continue
                    t = sum(p["t_point_h"] for p in parts)
                nf = v2.n_fields(parts[0]["area_deg2"], parts[0]["champ_eq"])
                cand = dict(camera=cam, label=parts[0]["label"], scenario=scen, filtre=scen, cible=tname, balayage=scan,
                            config=" + ".join(f"{p['mode']} {p['binning']}x{p['binning']} {p['vitesse']}".strip()
                                              for p in (parts[:1] if scen in ONE_CUBE else parts)),
                            t_point_h=t, n_champs=nf, champ_eq=parts[0]["champ_eq"],
                            duree_ans=t * nf / hours_per_year,
                            e_trame=" / ".join(f"{p['e_trame_superpix']:.3g}" for p in parts))
                if best is None or cand["duree_ans"] < best["duree_ans"]:
                    best = cand
            if best:
                out.append(best)
    # meilleur filtre par caméra et par cible
    for cam in sorted({b["camera"] for b in out}):
        for tname in PAIRS:
            c = [b for b in out if b["camera"] == cam and b["cible"] == tname]
            if c:
                b = dict(min(c, key=lambda b: b["duree_ans"]))
                b["filtre"] = b["scenario"]
                b["scenario"] = "best"
                out.append(b)
    return out


def write_csv(path, rows):
    if not rows:
        return
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{v:.5g}" if isinstance(v, float) else v) for k, v in r.items()})


def fmt_duree(a):
    d = a * 365.25
    return f"{d:.1f} j" if d < 60 else (f"{a * 12:.1f} mois" if a < 1.5 else f"{a:.2f} ans")


def figure(best, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    scens = sorted({b["scenario"] for b in best})
    cams = list(dict.fromkeys(b["camera"] for b in best))
    targets = list(PAIRS)
    fig, axes = plt.subplots(1, len(scens), figsize=(5.2 * len(scens), 4.6), sharey=True, squeeze=False)
    marks = "oDs^v<>Ph*X"
    for ax, scen in zip(axes[0], scens):
        for i, cam in enumerate(cams):
            ys = [next((b["duree_ans"] for b in best if b["camera"] == cam and b["scenario"] == scen
                        and b["cible"] == t), np.nan) for t in targets]
            x = np.arange(len(targets)) + (i - (len(cams) - 1) / 2) * 0.08
            lab = next(b["label"] for b in best if b["camera"] == cam)
            ax.plot(x, np.array(ys) * 365.25, marks[i % len(marks)], ms=6, label=lab, ls="none")
        ax.set_yscale("log")
        ax.set_xticks(range(len(targets)), targets, rotation=40, ha="right", fontsize=8)
        ax.set_title(f"{scen}) {SCEN[scen]}", fontsize=10)
        ax.grid(alpha=0.3, which="both")
    axes[0][0].set_ylabel("Durée calendaire (jours, 280 h/an)")
    axes[0][-1].legend(fontsize=7, loc="upper left", bbox_to_anchor=(1.01, 1))
    fig.tight_layout()
    fig.savefig(path, dpi=150, bbox_inches="tight")


def report(best, path, cic_par):
    lines = ["# Comparatif des caméras pour THÉSÉE (meilleure configuration par cible)", "",
             f"Élément SNR {ELEMENT}″, 280 h/an, ciel OMM référence, part parallèle du CIC = {cic_par}. "
             "Fiches marquées « verif » dans cameras_thesee.yaml : à vérifier.", ""]
    for scen in sorted({b["scenario"] for b in best}):
        lines += [f"## Scénario {scen} : {SCEN[scen]}", "",
                  "| Cible | " + " | ".join(dict.fromkeys(b["label"] for b in best)) + " |",
                  "|---" * (1 + len({b['camera'] for b in best})) + "|"]
        cams = list(dict.fromkeys(b["camera"] for b in best))
        for t in PAIRS:
            cells = []
            for c in cams:
                b = next((x for x in best if x["camera"] == c and x["scenario"] == scen and x["cible"] == t), None)
                cells.append(f"{fmt_duree(b['duree_ans'])} ({b['filtre']}, {b['balayage']}, {b['config']})"
                             if b else "—")
            lines.append(f"| {t} | " + " | ".join(cells) + " |")
        lines.append("")
    lines += ["## Filtres étroits : marge de chaque côté des raies extrêmes du groupe (v + 0,5 nm)", ""]
    for v in sorted({n.get("v_kms", 300.0) for n in base.niches(False).values()}):
        hw = narrow_halfwidth_kms(v)
        lines.append(f"- v = {v:g} km/s : " + ", ".join(f"{g} ± {w:.0f} km/s" for g, w in hw.items()))
    Path(path).write_text("\n".join(lines))


# ----------------------------------------------------------------------
def check(cat):
    """Un cas par mode sur W4/W5 : s'arrête à la première incompatibilité d'API."""
    n = base.niches(True)["w4w5"]
    cam = cat["nuvu_hnu1024"]
    for scan, sp in [("cont", cm.superpixel(cam, "pc", 1)), ("cont", cm.superpixel(cam, "em", 2)),
                     ("step", cm.superpixel(cam, "conv", 4, cam["conv"]["speeds"][0]))]:
        for scen in ("sep", "dbl", "nsep", "nmulti"):
            if scan == "step" and scen in ONE_CUBE:
                continue
            try:
                r = cube_time(cam, sp, scan, n, scen)
                print(f"OK  {scan} {sp.label:18s} scén. {scen} : t_pointé = {r['total_s'] / 3600:.2f} h, "
                      f"{r['e_trame_superpix']:.3g} e-/super-pixel/trame, fond autre bande {r['fond_autre_bande']:.3g}")
            except Exception:
                print(f"ÉCHEC {scan} {sp.label} scén. {scen}")
                traceback.print_exc()
                sys.exit(1)


def legacy(cat):
    """Reproduit run_thesee_reel.py (Nüvü, pixel 0,70″, binning logiciel 4×4, SN3/SN2 séparés) sur W4/W5."""
    n = base.niches(True)["w4w5"]
    cam = dict(cat["nuvu_hnu1024"], px_um=0.70 / cm.PLATE_SCALE * 1e3)   # pixel natif de 0,70″
    cam["conv"] = dict(cam["conv"], t_vshift_s=0.0)                       # 10,49 s exactement à 100 kHz
    for mode, scan, label in [("pc", "cont", "comptage"), ("em", "cont", "EMCCD"), ("conv", "step", "step-scan")]:
        sp = cm.superpixel(cam, mode, 1, cam["conv"]["speeds"][0] if mode == "conv" else None)
        ref = base.thesee_cube("alpha", "ccd" if mode == "conv" else mode, scan, n)
        new = cube_time(cam, sp, scan, n, "sep")
        print(f"{label:10s} : ref {ref['total_s'] / 3600:7.2f} h   ce script {new['total_s'] / 3600:7.2f} h   "
              f"écart {100 * (new['total_s'] / ref['total_s'] - 1):+.1f} %")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--legacy", action="store_true")
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--cams", default="")
    ap.add_argument("--scen", default="sep,dbl,nsep,nmulti")
    ap.add_argument("--cic-par", type=float, default=0.5, help="part parallèle du CIC des EMCCD (0 à 1)")
    a = ap.parse_args()
    base.SKY_FULL = base.omm_sky_full()
    cat = cm.load_catalog()
    if a.check:
        return check(cat)
    if a.legacy:
        return legacy(cat)
    cams = {k: v for k, v in cat.items() if not a.cams or k in a.cams.split(",")}
    niches_d = base.niches(False)
    if a.quick:
        niches_d = {k: niches_d[k] for k in ("w4w5", "w4w5_v")}
    with open(OUT / "erreurs.log", "w") as log:
        rows = run(cams, niches_d, a.scen.split(","), a.cic_par, log)
    write_csv(OUT / "cameras_detail.csv", rows)
    best = best_per_target(rows)
    write_csv(OUT / "comparatif_cameras_thesee.csv", best)
    figure(best, OUT / "comparatif_cameras_thesee.png")
    report(best, OUT / "REPORT.md", a.cic_par)
    print("->", OUT)


if __name__ == "__main__":
    main()
