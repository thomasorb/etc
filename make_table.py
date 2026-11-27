"""
Tableau des cas scientifiques et des paramètres d'observation (figure 1).

    python -m figure_candidature.make_table     (après run_cases)

Sorties : tableau_cas.csv, tableau_cas.tex (booktabs, à \\input dans Overleaf)
"""

import csv
from pathlib import Path

import numpy as np

from figure_candidature.cases import CASES, IFTS_LIST, THROUGHPUT

HERE = Path(__file__).parent
rows = list(csv.DictReader(open(HERE / "rho_cases.csv")))
for r in rows:
    for k in ("rho", "snr_fts", "snr_ifu", "element_arcsec", "T_h"):
        r[k] = float(r[k])


def sel(case, ifts, filt=None, scen=None):
    return [r for r in rows if r["case"] == case and r["ifts"] == ifts
            and (filt is None or r["filter"].startswith(filt))
            and (scen is None or r["scenario"] == scen)]


def rng(vals):
    lo, hi = min(vals), max(vals)
    return f"{lo:.2f}" if abs(hi - lo) < 0.005 else f"{lo:.2f}–{hi:.2f}"


def dist(c):
    if c.z > 0:
        return f"z = {c.z:g}"
    return f"{c.distance_pc / 1e6:g} Mpc" if c.distance_pc >= 1e5 else f"{c.distance_pc / 1e3:g} kpc"


out = []
for c in CASES:
    nar = sel(c.key, "compact", "Hα")
    sn3 = sel(c.key, "compact", "SN3")
    ref = sel(c.key, "compact", "Hα", "concept")[0]
    snr = ref["snr_fts"]
    elem = ref["element_arcsec"]
    elem5 = elem * max(1.0, 5.0 / snr) if snr > 0 else np.nan
    out.append({
        "Q": c.question,
        "Cas": c.name,
        "Distance": dist(c),
        "Taille (′)": f"{c.size_arcmin:g}",
        "SB Hα (erg/s/cm²/″²)": f"{c.halpha_sb:.0e}",
        "σ (km/s)": f"{c.sigma_kms:g}",
        "Continu (mag/″²)": "—" if c.continuum_mag is None else f"{c.continuum_mag:g}",
        "Élément visé (″)": f"{elem:.1f}",
        "Pose/pointé (h)": f"{c.T_hours:g}",
        "ρ compact, 9 nm": rng([r["rho"] for r in nar]),
        "ρ compact, SN3": rng([r["rho"] for r in sn3]),
        "SNR compact (9 nm)": f"{snr:.1f}",
        "Élément pour SNR 5 (″)": f"{elem5:.0f}" if elem5 >= 10 else f"{elem5:.1f}",
        "ρ méd. THÉSÉE": f"{np.median([r['rho'] for r in sel(c.key, 'thesee')]):.2f}",
        "ρ méd. SITELLE": f"{np.median([r['rho'] for r in sel(c.key, 'sitelle')]):.2f}",
        "Note": c.note,
    })

with open(HERE / "tableau_cas.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0]))
    w.writeheader()
    w.writerows(out)


# ------------------------------------------------------------------ LaTeX
def tex(s):
    return (s.replace("%", r"\%").replace("&", r"\&").replace("~", r"$\sim$")
            .replace("≈", r"$\approx$").replace("±", r"$\pm$").replace("σ", r"$\sigma$")
            .replace("×", r"$\times$").replace("–", "--").replace("′", r"$'$"))


def sci(s):
    m, e = s.split("e")
    return rf"${int(m)}\times10^{{{int(e)}}}$" if m != "1" else rf"$10^{{{int(e)}}}$"


qname = {"Q1": "Q1", "Q2": "Q2", "Q3": "Q3", "C": "Crabe"}
lines = [
    r"% Généré par figure_candidature/make_table.py (ETC thomasorb/etc) -- ne pas éditer à la main",
    r"% \usepackage{booktabs,threeparttable} ; police réduite conseillée (\footnotesize)",
    r"\begin{table*}",
    r"\centering\footnotesize",
    r"\begin{threeparttable}",
    r"\caption{Cas scientifiques, paramètres d'observation et rapport d'efficacité "
    r"$\rho = \mathrm{SNR}_\mathrm{iFTS}/\mathrm{SNR}_\mathrm{IFU}$ calculé par l'ETC "
    r"(même télescope, même pose, même élément, $R = 5000$ en H$\alpha$).}",
    r"\label{tab:cas}",
    r"\begin{tabular}{llcccccccccc}",
    r"\toprule",
    r" & & $\Sigma_{\mathrm{H}\alpha}$\tnote{a} & $\sigma$ & Élément & Pose & "
    r"\multicolumn{2}{c}{$\rho$ iFTS compact\tnote{b}} & SNR\tnote{c} & Élém. & "
    r"\multicolumn{2}{c}{$\rho$ médian} \\",
    r"\cmidrule(lr){7-8}\cmidrule(lr){11-12}",
    r" & Cas & & (km\,s$^{-1}$) & ($''$) & (h) & 9\,nm & SN3 & 9\,nm & SNR\,5 ($''$) & THÉSÉE & SITELLE \\",
    r"\midrule",
]
prev = None
for o in out:
    if prev is not None and o["Q"] != prev:
        lines.append(r"\addlinespace")
    prev = o["Q"]
    lines.append(" & ".join([
        qname[o["Q"]], tex(o["Cas"]), sci(o["SB Hα (erg/s/cm²/″²)"]), o["σ (km/s)"],
        o["Élément visé (″)"], o["Pose/pointé (h)"], tex(o["ρ compact, 9 nm"]),
        tex(o["ρ compact, SN3"]), o["SNR compact (9 nm)"], o["Élément pour SNR 5 (″)"],
        o["ρ méd. THÉSÉE"], o["ρ méd. SITELLE"]]).replace(".", "{,}") + r" \\")
lines += [
    r"\bottomrule",
    r"\end{tabular}",
    r"\begin{tablenotes}\footnotesize",
    r"\item[a] Brillance de surface H$\alpha$ intégrée (erg\,s$^{-1}$\,cm$^{-2}$\,arcsec$^{-2}$), ordre de grandeur.",
    r"\item[b] Plage sur deux scénarios de débit instrumental (iFTS/IFU) : 0,15/0,20 (valeurs par défaut de l'ETC) "
    r"et 0,49/0,31 (étude de concept : 39\,\% et 25\,\% au total, télescope inclus).",
    r"\item[c] SNR de H$\alpha$ intégré de l'iFTS compact (CDK1000, 0,63\,m$^2$) dans la pose indiquée, "
    r"filtre de 9\,nm, scénario de l'étude de concept ; la colonne suivante donne l'élément spatial "
    r"(binning) qui porte ce SNR à 5.",
    r"\item Communs : ciel sombre (ESO SkyCalc), iFTS à l'ordre maximal compatible avec le filtre, "
    r"EMCCD Nüvü HNu~1024 (comptage de photons si $\lambda<0{,}3$\,e$^-$/pixel/lecture, sinon mode EM), "
    r"IFU sur CCD (3\,e$^-$) ; continu de vieille population stellaire quand il y a lieu.",
    r"\end{tablenotes}",
    r"\end{threeparttable}",
    r"\end{table*}",
]
(HERE / "tableau_cas.tex").write_text("\n".join(lines) + "\n")

for o in out:
    print(" | ".join(f"{v}" for k, v in o.items() if k != "Note"))
print("->", HERE / "tableau_cas.{csv,tex}")
