"""
Rapport du mode d'observation (Interferometer.scan_report) pour les cas
niches de la v4 : SITELLE (Calar Alto), THÉSÉE (OMM) et C1 x1 (site sombre,
nominale), niches 1 à 9 et PN de M31 (niche 10).

    python niches/c1/scan_report_niches.py

Pour chaque cube :
  - « v4 (pas à pas) » : l'échantillonnage réellement utilisé dans les
    calculs v4 (step_scan, Nyquist au bord bleu de la fenêtre pour THÉSÉE
    et C1, ordre 8 / 6 pour SITELLE) ;
  - « continu x2 » (THÉSÉE et C1) : le même instrument en
    scan_mode='continuous' (suréchantillonnage 2, défaut du mode continu).
La pose du cube est le pose_s de c1_v4_detail.csv (cas « principal »).
Les temps de v4 n'ont PAS été recalculés en mode continu.
Sorties : v4/modes_observation.csv et v4/MODES_OBSERVATION.md.
"""

import csv
import sys
import warnings
from pathlib import Path

import numpy as np
import astropy.units as u

HERE = Path(__file__).resolve().parent
OUT = HERE / "v4"
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
import compare_niches_v2 as cv  # noqa: E402
import run_c1_v2 as v2  # noqa: E402
import run_c1_v3 as v3  # noqa: E402
import run_c1_v4 as v4  # noqa: E402
from etc.fts_modes import ScanningInterferometer, r_halpha_for  # noqa: E402

INSTR = {  # clé du CSV -> (spec, libellé)
    ("SITELLE", "sombre", "ORB (Calar Alto 3,5 m)"): (v4.sitelle_spec(7.5), "SITELLE"),
    ("THESEE", "OMM", "globale 0,35"): (v2.thesee_spec(), "THÉSÉE"),
    ("C1_x1", "sombre", "nominale"): (v3.c1_spec("nominale"), "C1 x1 (sombre)"),
}
LINES = {"Halpha": 6562.8 * u.AA, "OIII": 5006.84 * u.AA}


def niche_of(key, m):
    return v4.pn_niche(float(m)) if key == "m31pn" else v4.NICHES[key]


def cube_kwargs(spec, n):
    """Arguments d'échantillonnage du cube, comme cv.fts_cubes (sans scène)."""
    variant, crit, _ = v4.setup(n)
    req = cv.requirements(n, variant)
    if spec["kind"] == "stepscan":
        out = []
        for fname, fd in spec["filters"].items():
            sel = [k for k in req if cv.req_group(k) in fd["groups"] and k in crit]
            if not sel:
                continue
            out.append((fname, dict(
                R_halpha=r_halpha_for(fd["R"], fd["R_ref_AA"] * u.AA),
                bandwidth=tuple(b * u.AA for b in fd["band_AA"]), order=fd["order"],
                step=fd["step_nm"] * np.cos(np.deg2rad(spec.get("off_axis_deg", 0.0))) * u.nm)))
        return out
    bands = [cv.group_band_AA(g, n["v_kms"]) for g in sorted({cv.req_group(k) for k in req})]
    win = (min(b[0] for b in bands) * u.AA, max(b[1] for b in bands) * u.AA)
    return [("multi", dict(R_halpha=float(spec["R"]), bandwidth=win, order=spec["order"]))]


def build(spec, kw, mode):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return ScanningInterferometer(throughput=1.0, pixel_size=1 * u.arcsec,
                                      zpd_fraction=spec.get("zpd_fraction", 0.2),
                                      scan_mode=mode, **kw)


def main():
    rows = [r for r in csv.DictReader(open(OUT / "c1_v4_detail.csv", encoding="utf-8"))
            if r["cas"] == "principal"
            and (r["instrument"], r["site"], r["variante_transmission"]) in INSTR]
    table, texts = [], []
    for r in rows:
        spec, lab = INSTR[(r["instrument"], r["site"], r["variante_transmission"])]
        n = niche_of(r["niche_key"], r["m5007"] or 0)
        T = float(r["pose_s"])
        name = r["niche"] + (f" (m5007 = {float(r['m5007']):g})" if r["m5007"] else "")
        cubes = cube_kwargs(spec, n)
        modes = ["step_scan"] + (["continuous"] if spec["kind"] == "continuous" else [])
        for fname, kw in cubes:
            for mode in modes:
                ins = build(spec, kw, mode)
                p = ins.scan_report(T * u.s, lines=LINES)
                lo, hi = (b.to_value(u.nm) for b in ins.bandwidth)
                tag = "v4 (pas à pas)" if mode == "step_scan" else "continu x2"
                n_v4 = int(r["n_pas"].split()[0]) if mode == "step_scan" else None
                table.append(dict(
                    niche=name, cube=r["cube"], instrument=lab, filtre=fname, mode=tag,
                    bande_nm=f"{lo:.1f}-{hi:.1f}", ordre=p.order,
                    pas_nyquist_nm=f"{p.nyquist_step_nm:.2f}", pas_nm=f"{p.step_nm:.2f}",
                    n_pas=p.step_nb, n_pas_v4=n_v4 if n_v4 is not None else "",
                    zpd=p.zpd_index, opd_max_cm=f"{p.opd_max_nm * 1e-7:.4f}",
                    pose_cube_s=f"{T:.0f}",
                    t_pas_1passe_s=f"{p.passes[1][0]:.3f}", fps_1passe=f"{p.passes[1][1]:.2f}",
                    vitesse_1passe_nm_s=f"{p.passes[1][2]:.1f}" if mode == "continuous" else "",
                    t_pas_4passes_s=f"{p.passes[4][0]:.3f}", fps_4passes=f"{p.passes[4][1]:.2f}",
                    R_Halpha=f"{p.resolution['Halpha']:.0f}", R_OIII=f"{p.resolution['OIII']:.0f}",
                    perte_sinc_bord_bleu=(f"{np.sinc(p.step_nm / lo):.3f}"
                                          if mode == "continuous" else "")))
                texts.append((f"{name} | {r['cube']} | {lab} | {fname} | {tag} | "
                              f"bande {lo:.1f}-{hi:.1f} nm | pose {T:.0f} s", p.report()))
    v4.write(OUT / "modes_observation.csv", table)

    with open(OUT / "MODES_OBSERVATION.md", "w", encoding="utf-8") as f:
        f.write("# Modes d'observation des cas niches (v4)\n\n"
                "Produit par `niches/c1/scan_report_niches.py` avec "
                "`Interferometer.scan_report()`. Tableau complet : `modes_observation.csv`.\n\n"
                "Les temps de pose sont ceux de la v4 (cas « principal ») ; ils n'ont pas été "
                "recalculés en mode continu. Pas et OPD effectifs (sans correction d'angle).\n\n"
                "## Synthèse\n\n"
                "| Niche | Instrument | Mode | Bande (nm) | Ordre | Pas (nm) | Pas total | Pose cube (s) "
                "| t/pas 1 passe (s) | fps 1 passe | Vitesse (nm/s) | R(Hα) | R([O III]) | sinc bord bleu |\n"
                "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|\n")
        for t in table:
            f.write(f"| {t['niche']} | {t['instrument']} | {t['mode']} | {t['bande_nm']} | {t['ordre']} "
                    f"| {t['pas_nm']} | {t['n_pas']} | {t['pose_cube_s']} | {t['t_pas_1passe_s']} "
                    f"| {t['fps_1passe']} | {t['vitesse_1passe_nm_s'] or '—'} | {t['R_Halpha']} "
                    f"| {t['R_OIII']} | {t['perte_sinc_bord_bleu'] or '—'} |\n")
        f.write("\n## Rapports détaillés\n\n")
        for title, rep in texts:
            f.write(f"### {title}\n\n```\n{rep}\n```\n\n")
    bad = [t for t in table if t["n_pas_v4"] != "" and int(t["n_pas_v4"]) != t["n_pas"]]
    print(len(table), "cubes ;", len(bad), "écarts de nombre de pas avec v4")
    for b in bad:
        print("  ", b["niche"], b["instrument"], b["n_pas"], "v4:", b["n_pas_v4"])
    print("->", OUT)


if __name__ == "__main__":
    main()
