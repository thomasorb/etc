"""
Comparaison spectro / IFTS pour la liste de cibles de targets.py.

    python -m etc.run_targets

Sorties : tableau récapitulatif (Halpha), CSV complet par raie, figures.
Même temps TOTAL de pose pour les deux instruments. Deux versions du FTS :
  - ordre 0 (cas idéal, N pas = Nyquist de lambda_max),
  - ordre maximal compatible avec le filtre (comme SITELLE : bien moins de
    pas, donc bien moins de lectures ; seul le contraste de modulation est
    réduit par rapport à la réalité, ici m = 1).
"""

import csv

import numpy as np
import astropy.units as u
import matplotlib.pyplot as plt

from etc.stellar import StellarSpectrum
from etc.sky import SkySpectrum
from etc.emission import EmissionLineSpectrum
from etc.telescope import Telescope
from etc.spectrograph import Spectrograph
from etc.interferometer import Interferometer
from etc.detector import Detector
from etc.snr import line_snr_diff
from etc.common import crop_to_bandwidth
from etc.targets import TARGETS, SB

# ------------------------------------------------------------ configuration
TELESCOPE = Telescope(collecting_area=8.7 * u.m**2, throughput=0.85)  # CFHT
# TELESCOPE = Telescope(collecting_area=1.9 * u.m**2, throughput=0.80) # OMM 1.6 m

PIXEL = 0.3 * u.arcsec
SPECTRO_THROUGHPUT = 0.20
FTS_THROUGHPUT = 0.15

# Camera Nuvu HNu 1024 (fiche 3.4.7) : modele 'alpha' | 'gamma' | 'omega'
MODEL = "gamma"
GAIN = 5000
PHOTON_COUNTING = True   # False : mode lineaire (F2 = 2, bruit de lecture)

# FTS : EMCCD, balayage continu, une lecture toutes les 1/fps s
DET_FTS = Detector.hnu1024(MODEL, gain=GAIN, photon_counting=PHOTON_COUNTING)

# spectro : meme camera en mode conventionnel (3 e- @ 100 kHz, une lecture par pose)
DET_SPECTRO = Detector(bias_noise=3 * u.electron,
                       dark_current=DET_FTS.dark_current)

# champs de vue (arcmin2) : parametres a verifier (IFU type MUSE-WFM, IFTS type SITELLE)
IFU_FOV = 1.0
FTS_FOV = 121.0

SNR_TARGET = 5.0
DO_SCAN = True
SB_GRID = np.logspace(-19, -14, 11)

# ------------------------------------------------------------ scène
SKY = SkySpectrum.dark().to_energy_flux()
SB_UNIT_LINE = 1e-16  # brillance de référence, mise à l'échelle ensuite


def make_emission(t, sb, wave_obs):
    """Raies au repos sur la grille repos, ramenées à la grille observée
    (flux de raie conservé : densité / (1+z))."""
    ctor = (EmissionLineSpectrum.hii_region if t.kind == "hii"
            else EmissionLineSpectrum.supernova_remnant)
    rest = ctor(wavelength=wave_obs / (1 + t.z),
                halpha_surface_brightness=sb * SB,
                sigma_velocity=t.sigma_kms * u.km / u.s)
    return rest.flux / (1 + t.z)


def base_scene(t):
    """Ciel + continuum stellaire (sans les raies)."""
    if t.continuum_mag is None:
        return SKY
    stellar = (StellarSpectrum.old_population()
               .scale_to_surface_brightness(t.continuum_mag))
    return SKY + stellar


def scene_for(base, line_unit_flux, sb):
    return base._clone(flux=base.flux + line_unit_flux * (sb / SB_UNIT_LINE))


# ------------------------------------------------------------ instruments
def instruments(t, band):
    spectro = Spectrograph(throughput=SPECTRO_THROUGHPUT, R_halpha=t.R,
                           bandwidth=band, pixel_size=PIXEL,
                           detector=DET_SPECTRO, binning=t.binning)
    fts0 = Interferometer(throughput=FTS_THROUGHPUT, R_halpha=t.R,
                          bandwidth=band, pixel_size=PIXEL,
                          detector=DET_FTS, binning=t.binning,
                          order=0, zpd_fraction=0.0, name="FTS ordre 0")
    ftsn = Interferometer(throughput=FTS_THROUGHPUT, R_halpha=t.R,
                          bandwidth=band, pixel_size=PIXEL,
                          detector=DET_FTS, binning=t.binning,
                          order=None, zpd_fraction=0.0, name="FTS ordre max")
    return {"spectro": spectro, "fts0": fts0, "ftsn": ftsn}


def measure(inst, scene, cont, lam_obs, T):
    """SNR par difference (avec raies - sans raies), spectres attendus."""
    obs = inst.observe(scene, TELESCOPE, T)
    obs_c = inst.observe(cont, TELESCOPE, T)
    return line_snr_diff(obs, obs_c, lam_obs, inst.fwhm_at(lam_obs))


def sb_limit(snr_curve, sb_grid, target_snr):
    """Brillance pour SNR = target_snr (interpolation log-log), NaN si la
    courbe n'atteint pas / ne contient pas cette valeur."""
    s = np.array([np.nan if r is None else r for r in snr_curve], float)
    ok = np.isfinite(s) & (s > 0)
    if ok.sum() < 2 or not (s[ok].min() <= target_snr <= s[ok].max()):
        return np.nan
    idx = np.argsort(s[ok])
    return float(np.exp(np.interp(np.log(target_snr),
                                  np.log(s[ok][idx]),
                                  np.log(sb_grid[ok][idx]))))


# ------------------------------------------------------------ boucle
rows, summary, curves = [], [], {}

for t in TARGETS:
    base = base_scene(t)
    line_unit = make_emission(t, SB_UNIT_LINE, SKY.wavelength)
    scene = scene_for(base, line_unit, t.halpha_sb)
    res_arcsec = (PIXEL * t.binning).to_value(u.arcsec)
    res_pc = res_arcsec / 206265.0 * t.distance_pc

    # temps total identique pour cartographier la meme aire
    n_fts = int(np.ceil(t.map_arcmin2 / FTS_FOV))
    n_ifu = int(np.ceil(t.map_arcmin2 / IFU_FOV))
    T_fts = t.T
    T_ifu = t.T * n_fts / n_ifu

    for fname, (lo, hi) in t.filters:
        band = (lo * (1 + t.z) * u.AA, hi * (1 + t.z) * u.AA)
        insts = instruments(t, band)
        win = (band[0] - 60 * u.AA, band[1] + 60 * u.AA)
        sc = crop_to_bandwidth(scene, win)
        cont = crop_to_bandwidth(base, win)

        plan = insts["fts0"].plan(T_fts), insts["ftsn"].plan(T_fts)
        times = {"spectro": T_ifu, "fts0": T_fts, "ftsn": T_fts}

        ha_obs = 6562.8 * (1 + t.z) * u.AA
        ha = {}
        for line in t.lines:
            lam_obs = line * (1 + t.z) * u.AA
            if not (band[0] < lam_obs < band[1]):
                continue
            r = {k: measure(i, sc, cont, lam_obs, times[k])
                 for k, i in insts.items()}
            if any(v is None for v in r.values()):
                continue
            rows.append({"target": t.name, "filter": fname, "line_A": line,
                         "T_fts_h": T_fts.to_value(u.h),
                         "T_ifu_h": T_ifu.to_value(u.h), "binning": t.binning,
                         **{f"snr_{k}": v["snr"] for k, v in r.items()},
                         **{f"e_{k}": v["signal"] for k, v in r.items()}})
            if abs(line - 6562.8) < 1e-3:
                ha = {k: v["snr"] for k, v in r.items()}

        if not ha:
            continue

        # spectro a meme temps PAR POINTE (reference, sans avantage de champ)
        r_same = measure(insts["spectro"], sc, cont, ha_obs, T_fts)
        snr_same = np.nan if r_same is None else r_same["snr"]

        lim = {k: np.nan for k in insts}
        if DO_SCAN:
            cur = {k: [] for k in insts}
            for sb in SB_GRID:
                sc_sb = crop_to_bandwidth(scene_for(base, line_unit, sb), win)
                for k, i in insts.items():
                    r = measure(i, sc_sb, cont, ha_obs, times[k])
                    cur[k].append(None if r is None else r["snr"])
            lim = {k: sb_limit(cur[k], SB_GRID, SNR_TARGET) for k in insts}
            curves[(t.name, fname)] = cur

        summary.append({
            "target": t.name, "Q": t.question, "filter": fname,
            "T_fts_h": T_fts.to_value(u.h), "T_ifu_h": T_ifu.to_value(u.h),
            "n_pointings_fts": n_fts, "n_pointings_ifu": n_ifu,
            "res_arcsec": res_arcsec, "res_pc": res_pc,
            "SB": t.halpha_sb, "N_steps_ord0": plan[0]["n_steps"],
            "N_steps_max": plan[1]["n_steps"], "order_max": plan[1]["order"],
            "snr_spectro_sameT": snr_same,
            "snr_spectro_map": ha["spectro"], "snr_fts0": ha["fts0"],
            "snr_ftsn": ha["ftsn"],
            "ratio_sameT": ha["ftsn"] / snr_same,
            "ratio_map": ha["ftsn"] / ha["spectro"],
            "sblim_spectro": lim["spectro"], "sblim_fts0": lim["fts0"],
            "sblim_ftsn": lim["ftsn"],
        })

# ------------------------------------------------------------ sorties
print(f"\nSNR de Halpha integre. FTS = EMCCD G={DET_FTS.gain:g}")
print("  sameT : spectro a la meme pose PAR POINTE que le FTS")
print("  map   : meme temps TOTAL pour cartographier l'aire de la cible\n")
hdr = (f"{'cible':<46}{'filtre':<14}{'Tfts':>5}{'Tifu':>6}{'res(pc)':>9}"
       f"{'spec sameT':>11}{'spec map':>9}{'FTS max':>8}{'F/spec sameT':>13}{'F/spec map':>11}")
print(hdr)
for s_ in summary:
    print(f"{s_['target'][:45]:<46}{s_['filter']:<14}{s_['T_fts_h']:5.1f}"
          f"{s_['T_ifu_h']:6.2f}{s_['res_pc']:9.3g}{s_['snr_spectro_sameT']:11.1f}"
          f"{s_['snr_spectro_map']:9.1f}{s_['snr_ftsn']:8.1f}"
          f"{s_['ratio_sameT']:13.2f}{s_['ratio_map']:11.2f}")

if DO_SCAN:
    print(f"\nBrillance Halpha limite (SNR = {SNR_TARGET:g}), erg/s/cm2/arcsec2\n")
    for s in summary:
        print(f"{s['target'][:49]:<50}{s['filter']:<14}"
              f"spectro {s['sblim_spectro']:.2e}  FTS0 {s['sblim_fts0']:.2e}  "
              f"FTSmax {s['sblim_ftsn']:.2e}")

with open("snr_lines.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]))
    w.writeheader(); w.writerows(rows)
with open("snr_summary.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(summary[0]))
    w.writeheader(); w.writerows(summary)

# figure 1 : rapport SNR(FTS)/SNR(spectro)
colors = {"Q1": "tab:red", "Q2": "tab:green", "Q3": "tab:blue"}
fig, ax = plt.subplots(figsize=(8, 0.45 * len(summary) + 1.5))
y = np.arange(len(summary))
ax.barh(y + 0.2, [s["ratio_map"] for s in summary], 0.4,
        color=[colors[s["Q"]] for s in summary], label="meme temps total (aire cartographiee)")
ax.barh(y - 0.2, [s["ratio_sameT"] for s in summary], 0.4,
        color=[colors[s["Q"]] for s in summary], alpha=0.4, label="meme pose par pointe")
ax.axvline(1, color="k", lw=1)
ax.set_yticks(y)
ax.set_yticklabels([f"{s['target'][:38]} | {s['filter'].split()[0]}" for s in summary],
                   fontsize=7)
ax.set_xscale("log"); ax.set_xlabel("SNR(Halpha) FTS (ordre max) / spectro")
ax.invert_yaxis(); ax.legend(fontsize=7)
fig.tight_layout(); fig.savefig("fts_vs_spectro_ratio.png", dpi=200)

# figure 2 : SNR en fonction de la brillance
if DO_SCAN:
    n = len(curves); ncol = 3; nrow = int(np.ceil(n / ncol))
    fig, axs = plt.subplots(nrow, ncol, figsize=(4 * ncol, 3 * nrow),
                            squeeze=False, sharey=True)
    for ax, ((name, fname), cur) in zip(axs.flat, curves.items()):
        for k, ls in (("spectro", "--"), ("fts0", ":"), ("ftsn", "-")):
            ax.loglog(SB_GRID, np.where(np.array(cur[k], float) > 0,
                                        np.array(cur[k], float), np.nan),
                      ls, label=k)
        ax.axhline(SNR_TARGET, color="grey", lw=0.8)
        ax.set_title(f"{name[:34]}\n{fname}", fontsize=7)
        ax.set_xlabel("Halpha SB [erg/s/cm2/arcsec2]", fontsize=7)
    axs.flat[0].legend(fontsize=7)
    fig.tight_layout(); fig.savefig("snr_vs_sb.png", dpi=200)
