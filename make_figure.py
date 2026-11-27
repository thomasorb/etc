"""
Figure 1 du programme de recherche : espace des paramètres (champ linéaire,
résolution spatiale effective) des observations 3D du gaz ionisé.

    python -m figure_candidature.make_figure    (après run_cases)

Conventions
-----------
* Champ linéaire = √(aire du champ) ; un instrument à plusieurs modes est un
  segment entre ses modes extrêmes.
* Couleur = résolution spectrale MAXIMALE en rouge (Hα), rampe séquentielle.
* Étoile pleine = iFTS proposé, sans pénalité de bruit (« point idéal »).
* Région = « IFU dispersif équivalent » d'un iFTS, à partir de
  rho = SNR_iFTS / SNR_IFU (même télescope, même pose, même élément, même R)
  calculé par l'ETC (run_cases.py) sur tous les cas, filtres et scénarios
  de débit. Pour retrouver le SNR de l'IFU, l'iFTS peut
    - poser 1/rho² fois plus longtemps : son champ équivalent devient F·rho ;
    - ou sommer ses pixels : sa résolution équivalente devient r/rho.
  Toute combinaison (F·rho^a, r/rho^(1-a)), 0 ≤ a ≤ 1, est équivalente.
  La région va de rho_min à rho_max ; le trait pointillé est rho médian.
"""

import csv
from pathlib import Path

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Polygon, Patch

HERE = Path(__file__).parent

# ------------------------------------------------------------ couleurs
TEXT = "#191919"
TEXT2 = "#666666"
R_BINS = [(4000, "#bcd7f5", "R < 4 000"),
          (8000, "#5a9be6", "4 000 ≤ R < 8 000"),
          (np.inf, "#16437d", "R ≥ 8 000")]
IFTS_COL = {"compact": "#f47230", "thesee": "#00b894", "sitelle": "#6a4ce2"}


def color_R(R):
    for lim, c, _ in R_BINS:
        if R < lim:
            return c


# ------------------------------------------------------------ instruments
# (nom, [(champ linéaire ′, résolution effective ″), ...], R max, type, décalage étiquette)
# type : 'ifu' | 'ifts' | 'imageur'. Sources : voir instruments_reference.csv
INSTRUMENTS = [  # (..., décalage de l'étiquette, indice du point étiqueté)
    ("HARMONI", [(0.0115, 0.010), (0.124, 0.060)], 18000, "ifu", (8, -4), 0),
    ("MAVIS", [(0.050, 0.025), (0.100, 0.050)], 15000, "ifu", (-12, -14), 0),
    ("MUSE (NFM → WFM)", [(0.125, 0.05), (1.0, 0.6)], 3600, "ifu", (-108, 3), 1),
    ("BlueMUSE (bleu, sans Hα)", [(1.0, 0.7)], 3500, "ifu", (8, -10), 0),
    ("KCWI", [(0.22, 0.70), (0.43, 1.35)], 13000, "ifu", (-34, 3), 0),
    ("LVM", [(26.6, 35.3)], 4000, "ifu", (8, -3), 0),
    ("Dragonfly SLM", [(101.0, 5.0)], 800, "imageur", (-30, -14), 0),
    ("SITELLE", [(11.0, 0.8)], 10000, "ifts", (8, 2), 0),
    ("THÉSÉE", [(6.0, 1.5)], 10000, "ifts", (-44, -3), 0),
]

# concepts : (nom, champ ′, résolution ″, clé ETC ou None, style, décalage)
CONCEPTS = [
    ("iFTS compact", 40.0, 2.0, "compact", "full", (8, -3)),
    ("1k", 20.0, 2.0, None, "small", (-6, -15)),
    ("THÉSÉE 12′", 12.0, 1.5, None, "small", (-22, 9)),
    ("Gemini (option, PIR)", 2.5, 0.15, None, "open", (7, -3)),
    ("ELT (option, sans OA)", 4.0, 0.4, None, "open", (8, -3)),
]

# régions : iFTS dont l'ETC fournit rho, point de départ (champ, résolution)
REGIONS = {"compact": ("iFTS compact", 40.0, 2.0)}
# THÉSÉE et SITELLE ont des rho presque identiques (voir le tableau) : on ne
# trace que la région du compact pour garder la figure lisible.

# tailles des cibles des cas scientifiques (champ linéaire ′)
TARGET_SIZES = [("Persée, Crabe", 5.0), ("Galaxies", 10.0),
                ("Halos", 30.0), ("SNR", 180.0)]


def load_rho():
    rho = {}
    with open(HERE / "rho_cases.csv") as f:
        for r in csv.DictReader(f):
            rho.setdefault(r["ifts"], []).append(float(r["rho"]))
    return {k: np.array(v) for k, v in rho.items()}


def equivalent_polygon(F, r, rho_lo, rho_hi, n=30):
    a = np.linspace(0, 1, n)
    inner = np.c_[F * rho_hi**a, r / rho_hi**(1 - a)]
    outer = np.c_[F * rho_lo**a, r / rho_lo**(1 - a)][::-1]
    return np.vstack([inner, outer])


def main():
    rho = load_rho()
    plt.rcParams.update({"font.size": 9, "text.color": TEXT,
                         "axes.labelcolor": TEXT, "xtick.color": TEXT2,
                         "ytick.color": TEXT2, "axes.edgecolor": TEXT2})
    fig, ax = plt.subplots(figsize=(12.5, 6.6))

    XMIN, XMAX, YMIN, YMAX = 0.008, 250, 0.006, 70

    # ---------------- famille des IFTS (Nyquist : pixel = FWHM / 2)
    theta = np.logspace(np.log10(YMIN), np.log10(YMAX), 400)
    for Npix, ls in zip([1000, 2000, 4000, 8000], [":", "--", "-.", "-"]):
        fov = Npix * theta / 2 / 60
        ax.plot(fov, theta, color=TEXT2, lw=0.9, ls=ls, zorder=1)
        k = np.searchsorted(theta, 0.03)
        ax.text(fov[k], theta[k], f"{Npix // 1000}k × {Npix // 1000}k",
                fontsize=7.5, color=TEXT2, rotation=-27, ha="center",
                va="center", bbox=dict(fc="white", ec="none", pad=0.5), zorder=2)
    ax.fill_betweenx(theta, theta * 1000 / 2 / 60, theta * 8000 / 2 / 60,
                     color="#e8e8e8", zorder=0, lw=0)
    ax.text(0.32, 0.0125, "Famille des IFTS\n(détecteur 1k à 8k, Nyquist)",
            fontsize=8.5, color=TEXT2, ha="center", style="italic")

    # ---------------- régions « IFU dispersif équivalent »
    for key, (label, F, r) in REGIONS.items():
        v = rho[key]
        lo, hi, med = v.min(), v.max(), np.median(v)
        col = IFTS_COL[key]
        poly = equivalent_polygon(F, r, lo, hi)
        filled = key == "compact"
        ax.add_patch(Polygon(poly, closed=True, fc=col if filled else "none",
                             alpha=0.22 if filled else 1, ec="none", zorder=3))
        ax.add_patch(Polygon(poly, closed=True, fc="none", ec=col,
                             lw=1.4 if filled else 1.0,
                             ls="-" if filled else (0, (4, 2)), zorder=4))
        a = np.linspace(0, 1, 30)
        ax.plot(F * med**a, r / med**(1 - a), color=col, lw=1.6 if filled else 1.1,
                ls=(0, (1.5, 1.5)), zorder=4)
        # étiquette au coin « long temps de pose » (champ réduit)
        ax.text(F * lo * 0.85, r * 1.15,
                f"{label} :\nIFU dispersif équivalent\nρ = {lo:.2f} à {hi:.2f}\n(médiane {med:.2f}, pointillé)".replace(".", ","),
                ha="right", va="top", fontsize=7.5, color=TEXT, zorder=12,
                linespacing=1.2,
                bbox=dict(fc="white", ec=col, lw=0.8, pad=2, alpha=0.9))

    # ---------------- instruments existants / en construction
    for name, pts, R, typ, off, ia in INSTRUMENTS:
        pts = np.array(pts)
        col = color_R(R)
        marker = {"ifu": "o", "ifts": "D", "imageur": "s"}[typ]
        if len(pts) > 1:
            ax.plot(pts[:, 0], pts[:, 1], color=col, lw=2.5, zorder=8,
                    solid_capstyle="round")
        ax.scatter(pts[:, 0], pts[:, 1], s=70 if typ != "ifts" else 60,
                   marker=marker, color=col, edgecolor=TEXT, linewidth=0.7,
                   zorder=10)
        ax.annotate(name, pts[ia], xytext=off, textcoords="offset points",
                    fontsize=8.5, zorder=12)

    # ---------------- concepts proposés (points idéaux, sans pénalité de bruit)
    for name, F, r, key, style, off in CONCEPTS:
        if style == "full":
            ax.scatter(F, r, marker="*", s=420, color=IFTS_COL[key],
                       edgecolor=TEXT, linewidth=0.9, zorder=15)
            weight = "bold"
        elif style == "small":
            ax.scatter(F, r, marker="*", s=150, color="white",
                       edgecolor=TEXT, linewidth=0.9, zorder=15)
            weight = "normal"
        else:
            ax.scatter(F, r, marker="*", s=220, color="white",
                       edgecolor=TEXT2, linewidth=0.9, ls="--", zorder=15)
            weight = "normal"
        ax.annotate(name, (F, r), xytext=off, textcoords="offset points",
                    fontsize=8.5, fontweight=weight, zorder=16)
    # filiation THÉSÉE -> 12′ et 1k -> compact
    ax.annotate("", (12.0, 1.5), (6.0, 1.5),
                arrowprops=dict(arrowstyle="->", color=TEXT2, lw=0.8), zorder=9)
    ax.annotate("", (40.0, 2.0), (20.0, 2.0),
                arrowprops=dict(arrowstyle="->", color=TEXT2, lw=0.8), zorder=9)

    # ---------------- axes
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(XMIN, XMAX); ax.set_ylim(YMAX, YMIN)   # meilleure résolution en haut
    ax.set_xlabel("Champ de vue linéaire, √aire (arcmin)", fontsize=11)
    ax.set_ylabel("Résolution spatiale effective (arcsec)", fontsize=11)
    ax.grid(alpha=0.25, lw=0.5)

    # tailles des cibles en haut
    top = ax.secondary_xaxis("top")
    top.set_xticks([s for _, s in TARGET_SIZES])
    top.set_xticklabels([n for n, _ in TARGET_SIZES], rotation=0, ha="center",
                        fontsize=7.5)
    top.tick_params(length=4, color=TEXT2)
    labs = top.get_xticklabels()
    labs[0].set_horizontalalignment("right"); labs[1].set_horizontalalignment("left")
    top.set_xlabel("Taille typique des cibles (cas scientifiques)",
                   fontsize=8.5, color=TEXT2)

    # échelles physiques à droite (même quantité, autre unité)
    ticks = np.array([0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30])

    def phys_axis(pos, d_pc, label, fmt):
        a2 = ax.twinx()
        a2.spines["right"].set_position(("axes", pos))
        a2.set_yscale("log"); a2.set_ylim(ax.get_ylim())
        a2.set_yticks(ticks)
        a2.set_yticklabels([fmt(t * d_pc * 4.8481e-6) for t in ticks], fontsize=7.5)
        a2.minorticks_off()
        a2.set_ylabel(label, fontsize=8.5)
        return a2

    def pc(x):
        if x >= 1000:
            return f"{x / 1000:.2g} kpc"
        if x >= 10:
            return f"{x:.0f} pc"
        if x >= 0.1:
            return f"{x:.2g} pc"
        return f"{x * 206265:.0f} au"

    phys_axis(1.00, 2000, "Voie lactée, 2 kpc (SNR, Crabe)", pc)
    phys_axis(1.11, 10e6, "Galaxies proches, 10 Mpc", pc)
    phys_axis(1.22, 75e6, "Amas de Persée, 75 Mpc", pc)

    # zones
    ax.text(0.011, 0.045, "Optique adaptative\n(ELT, VLT)", fontsize=8, color=TEXT2)
    ax.text(0.11, 0.33, "IFU limités\npar le seeing", fontsize=8, color=TEXT2)
    ax.text(35, 60, "Très grands relevés", fontsize=8, color=TEXT2)

    # légende
    handles = [Line2D([0], [0], marker="o", ls="", markerfacecolor=c,
                      markeredgecolor=TEXT, markersize=8, label=l)
               for _, c, l in R_BINS]
    handles += [
        Line2D([0], [0], marker="o", ls="", mfc="white", mec=TEXT, ms=8, label="IFU dispersif"),
        Line2D([0], [0], marker="D", ls="", mfc="white", mec=TEXT, ms=7, label="IFTS existant"),
        Line2D([0], [0], marker="s", ls="", mfc="white", mec=TEXT, ms=7, label="Imageur à bande étroite"),
        Line2D([0], [0], color=TEXT2, lw=2.5, label="Segment : modes extrêmes"),
        Line2D([0], [0], marker="*", ls="", mfc=IFTS_COL["compact"], mec=TEXT, ms=14,
               label="iFTS proposé (point idéal)"),
        Line2D([0], [0], marker="*", ls="", mfc="white", mec=TEXT2, ms=11,
               label="Étape ou option"),
        Patch(fc=IFTS_COL["compact"], alpha=0.3, ec=IFTS_COL["compact"],
              label="IFU dispersif équivalent (ETC)"),
    ]
    ax.legend(handles=handles, loc="lower left", fontsize=7.5, ncol=2,
              title="Résolution spectrale max. en Hα · type", title_fontsize=7.5,
              framealpha=0.95)

    fig.tight_layout()
    for ext in ("svg", "pdf", "png"):
        fig.savefig(HERE / f"figure1.{ext}", dpi=200, bbox_inches="tight")
    print("->", HERE / "figure1.{svg,pdf,png}")


if __name__ == "__main__":
    main()
