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


def line_snr_fit(obs, templates, fwhms, half_window_fwhm=8.0, background=True,
                 combine="sum"):
    """SNR par ajustement linéaire pondéré de profils connus (borne de Fisher).

    Nouvelle fonction (n'affecte pas line_snr / line_snr_diff).

    Modèle, sur la réunion des fenêtres |lambda - lambda_i| <= half * FWHM_i :
        obs - fond_connu = sum_i a_i p_i (+ b si background)
    p_i : spectre ATTENDU de la composante i seule, observé avec le même
    instrument (même grille que obs). Flux estimé de i : a_i L_i, avec
    L_i = sum(p_i) (électrons totaux de la composante).
    Bruit : obs.meta['noise'] par bin, supposé indépendant.

    combine : 'sum' -> SNR de sum_i a_i L_i (ex. doublet [SII] sommé) ;
              'each' -> liste des SNR de chaque composante.
    """
    lam = obs.wavelength.to_value(u.AA)
    sig = obs.meta["noise"].to_value(u.electron)
    win = np.zeros(lam.shape, bool)
    P, L = [], []
    for tpl, fw in zip(templates, fwhms):
        p = tpl.flux.to_value(u.electron)
        if p.shape != lam.shape:
            raise ValueError("gabarit et observation sur des grilles différentes")
        fw = u.Quantity(fw, u.AA).to_value(u.AA)
        lam0 = lam[np.argmax(p)]
        win |= np.abs(lam - lam0) <= half_window_fwhm * fw
        P.append(p)
        L.append(p.sum())
    cols = [p[win] for p in P] + ([np.ones(win.sum())] if background else [])
    X = np.column_stack(cols)
    w = 1.0 / sig[win] ** 2
    cov = np.linalg.inv(X.T @ (X * w[:, None]))
    k = len(P)
    if combine == "each":
        return [float(L[i] / np.sqrt(L[i] ** 2 * cov[i, i])) for i in range(k)]
    g = np.array(L + ([0.0] if background else []))
    return float(np.sum(L) / np.sqrt(g @ cov @ g))


def fisher_covariance(obs, model, p0, dp, window=None):
    """Covariance (borne de Fisher) des paramètres d'un modèle non linéaire.

    model(p) -> électrons attendus sur la grille de obs (tableau) ;
    dp : pas des dérivées numériques (différences centrées) ;
    bruit : obs.meta['noise'] (bins indépendants).
    """
    sig = obs.meta["noise"].to_value(u.electron)
    w = np.ones(sig.shape, bool) if window is None else window
    p0 = np.asarray(p0, float)
    J = []
    for i in range(len(p0)):
        e = np.zeros_like(p0)
        e[i] = dp[i]
        J.append((np.asarray(model(p0 + e)) - np.asarray(model(p0 - e)))[w] / (2 * dp[i]))
    J = np.column_stack(J)
    wt = 1.0 / sig[w] ** 2
    return np.linalg.inv(J.T @ (J * wt[:, None]))


def joint_line_fit(obs, template, lines, v0=0.0, s0=20.0, dv=1.0, ds=1.0,
                   half_window_fwhm=8.0, fwhm=None, groups=None):
    """Ajustement conjoint de type ORCS (B1) : amplitudes libres, vitesse et
    dispersion COMMUNES à toutes les raies, fond constant.

    template(lam0, v_kms, sigma_kms) -> électrons attendus de la raie seule
    (même grille que obs). lines : {nom: (lam0 Å, électrons totaux L)}.
    groups : {nom_sortie: [noms]} pour un SNR de somme (ex. [SII]).
    Retourne {'snr': {nom: SNR}, 'sigma_v': km/s, 'sigma_sigma': km/s}.
    """
    names = list(lines)
    lam = obs.wavelength.to_value(u.AA)
    win = np.zeros(lam.shape, bool)
    for n in names:
        fw = fwhm(lines[n][0]) if fwhm is not None else 2.0
        win |= np.abs(lam - lines[n][0]) <= half_window_fwhm * fw
    cache = {}

    def prof(n, v, s):
        k = (n, round(v, 6), round(s, 6))
        if k not in cache:
            cache[k] = np.asarray(template(lines[n][0], v, s), float)
        return cache[k]

    def model(p):
        a, v, s, b = p[:len(names)], p[-3], p[-2], p[-1]
        return sum(a[i] * prof(n, v, s) for i, n in enumerate(names)) + b

    p0 = np.r_[np.ones(len(names)), v0, s0, 0.0]
    dp = np.r_[np.full(len(names), 1e-3), dv, ds, 1.0]
    cov = fisher_covariance(obs, model, p0, dp, window=win)
    L = np.array([lines[n][1] for n in names])
    snr = {n: float(1.0 / np.sqrt(cov[i, i])) for i, n in enumerate(names)}
    for g, members in (groups or {}).items():
        idx = [names.index(m) for m in members]
        gL = np.zeros(len(p0))
        gL[idx] = L[idx]
        snr[g] = float(L[idx].sum() / np.sqrt(gL @ cov @ gL))
    return {"snr": snr, "sigma_v": float(np.sqrt(cov[-3, -3])),
            "sigma_sigma": float(np.sqrt(cov[-2, -2]))}
