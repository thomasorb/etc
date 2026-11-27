"""
SNR des raies d'émission intégrées, spectrographe vs FTS.

Pour chaque raie : fenêtre de +-window_fwhm FWHM autour de lambda0, continu
estimé par la médiane (en densité par Å) de deux flancs
[inner, outer] FWHM, soustrait dans la fenêtre.

    signal = sum_fenêtre (e - c * dlam)
    bruit² = sum_fenêtre sigma_bin² + (sum_fenêtre dlam)² var(c)

avec sigma_bin = spec.meta['noise'] (analytique : photons du continu et du
ciel, dark, bias, gain EM) et var(c) l'erreur sur la moyenne des flancs.
Le SNR est donc celui du spectre ATTENDU (noise=False) ; la fraction du flux
de raie contenue dans la fenêtre est incluse dans le signal.
"""

import numpy as np
import astropy.units as u


def line_snr(spec, lam0, fwhm, window_fwhm=1.5, inner=3.0, outer=8.0):
    lam0 = u.Quantity(lam0).to_value(u.AA)
    fwhm = u.Quantity(fwhm).to_value(u.AA)

    lam = spec.wavelength.to_value(u.AA)
    e = spec.flux.to_value(u.electron)
    sig = spec.meta["noise"].to_value(u.electron)
    dlam = np.diff(spec.pixel_edges().to_value(u.AA))

    d = np.abs(lam - lam0)
    win = d <= window_fwhm * fwhm
    flank = (d > inner * fwhm) & (d <= outer * fwhm)

    if win.sum() < 1 or flank.sum() < 3:
        return None  # raie hors bande ou bande trop étroite

    dens = np.median(e[flank] / dlam[flank])
    signal = np.sum(e[win] - dens * dlam[win])

    var_cont = np.sum(sig[flank] ** 2) / np.sum(dlam[flank]) ** 2
    var = np.sum(sig[win] ** 2) + np.sum(dlam[win]) ** 2 * var_cont

    return {
        "lam0": lam0,
        "signal": signal,
        "noise": np.sqrt(var),
        "snr": signal / np.sqrt(var),
        "n_bins": int(win.sum()),
    }


def compare_snr(lines, spectro, spectro_obs, fts, fts_obs, **kw):
    """Tableau SNR(spectro), SNR(FTS), rapport, pour chaque raie en bande.

    lines : longueurs d'onde (Quantity ou Å). Chaque instrument utilise sa
    propre FWHM au niveau de la raie (fwhm_at).
    """
    rows = []
    for lam0 in lines:
        lam0 = u.Quantity(lam0, u.AA)
        a = line_snr(spectro_obs, lam0, spectro.fwhm_at(lam0), **kw)
        b = line_snr(fts_obs, lam0, fts.fwhm_at(lam0), **kw)
        if a is None or b is None:
            continue
        rows.append({"lam0": lam0.value, "spectro": a, "fts": b,
                     "ratio": b["snr"] / a["snr"]})

    print(f"{'lambda (A)':>11} {'e- spectro':>11} {'SNR spectro':>12} "
          f"{'e- FTS':>11} {'SNR FTS':>9} {'FTS/spectro':>12}")
    for r in rows:
        print(f"{r['lam0']:11.2f} {r['spectro']['signal']:11.1f} "
              f"{r['spectro']['snr']:12.2f} {r['fts']['signal']:11.1f} "
              f"{r['fts']['snr']:9.2f} {r['ratio']:12.2f}")
    return rows


def monte_carlo_snr(instrument, scene, telescope, exposure_time, lam0,
                    n=200, seed=0, **kw):
    """Vérification empirique : SNR = moyenne / écart-type du signal de raie
    mesuré sur n réalisations bruitées (continu soustrait comme ci-dessus)."""
    rng = np.random.default_rng(seed)
    fwhm = instrument.fwhm_at(lam0)
    vals = []
    for _ in range(n):
        obs = instrument.observe(scene, telescope, exposure_time,
                                 noise=True, rng=rng)
        r = line_snr(obs, lam0, fwhm, **kw)
        vals.append(r["signal"])
    vals = np.array(vals)
    return vals.mean() / vals.std(ddof=1)


def line_snr_diff(obs, obs_cont, lam0, fwhm, window_fwhm=1.5, inner=3.0, outer=8.0):
    """SNR d'une raie par DIFFERENCE de deux spectres attendus :

        signal = sum_fenetre (e_avec_raies - e_sans_raies)

    Les deux spectres doivent etre sur la meme grille (meme instrument, memes
    parametres). Plus aucune estimation du continu sur les flancs pour le
    signal : la structure deterministe du ciel (raies OH) et les raies
    voisines ne biaisent plus la mesure, et le SNR est lineaire en brillance
    quand le bruit est domine par le fond.

    bruit^2 = sum_fenetre sigma_bin^2 + (sum_fenetre dlam)^2 var(c), var(c)
    etant l'erreur sur la moyenne des flancs (soustraction du fond mesure).
    """
    lam0 = u.Quantity(lam0).to_value(u.AA)
    fwhm = u.Quantity(fwhm).to_value(u.AA)

    lam = obs.wavelength.to_value(u.AA)
    e = obs.flux.to_value(u.electron)
    ec = obs_cont.flux.to_value(u.electron)
    if e.shape != ec.shape:
        raise ValueError("obs et obs_cont doivent avoir la meme grille")
    sig = obs.meta["noise"].to_value(u.electron)
    dlam = np.diff(obs.pixel_edges().to_value(u.AA))

    d = np.abs(lam - lam0)
    win = d <= window_fwhm * fwhm
    flank = (d > inner * fwhm) & (d <= outer * fwhm)

    if win.sum() < 1 or flank.sum() < 3:
        return None

    signal = np.sum(e[win] - ec[win])
    var_cont = np.sum(sig[flank] ** 2) / np.sum(dlam[flank]) ** 2
    var = np.sum(sig[win] ** 2) + np.sum(dlam[win]) ** 2 * var_cont

    return {"lam0": lam0, "signal": signal, "noise": np.sqrt(var),
            "snr": signal / np.sqrt(var), "n_bins": int(win.sum())}
