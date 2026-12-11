"""
Passerelle vers ORB / ORCS (github.com/thomasorb/orb, thomasorb/orcs).

ORB n'est importé qu'à l'appel : l'ETC reste utilisable sans ORB.

- Spectrum.convert_to_orb() : un spectre issu d'un FTS de l'ETC (Simulation.run(), ou tout
  spectre dont meta["orb"] contient l'interférogramme et ses paramètres) est recalculé par ORB
  à partir de son interférogramme (RealInterferogram.get_spectrum() : -moyenne, rampe de
  Mertz, FFT, axe en cm-1 d'ORB). Le résultat (orb.fft.RealSpectrum) a les paramètres
  d'observation (step, order, zpd_index, step_nb…) et se fitte directement :
  spec.convert_to_orb().fit(["Halpha", "[NII]6583"], fmodel="sinc").
  Pour tout autre spectre (ciel, spectrographe…), on obtient un orb.core.Cm1Vector1d
  (axe en cm-1 régulier, interpolé) : utilisable dans ORB, mais pas fittable comme un spectre
  FTS sans paramètres d'observation.
- Interferogram.convert_to_orb(params) : orb.fft.RealInterferogram.
"""

import numpy as np
import astropy.units as u


def _import_orb():
    try:
        import orb.fft
        import orb.core
    except ImportError as exc:  # pragma: no cover
        raise ImportError("ORB n'est pas installé dans cet environnement "
                          "(github.com/thomasorb/orb ; sur lucie : conda activate orb3)") from exc
    return orb


def interferogram_to_orb(interf, params):
    """Interferogram de l'ETC -> orb.fft.RealInterferogram (erreurs = écart-type du modèle de bruit)."""
    orb = _import_orb()
    p = dict(params)
    p.setdefault("step", float(interf.opd_step.to_value(u.nm)))
    p.setdefault("order", int(interf.order))
    p.setdefault("zpd_index", int(interf.zpd_index))
    p.setdefault("step_nb", int(interf.size))
    p.setdefault("calib_coeff", 1.0)
    p.setdefault("calib_coeff_orig", p["calib_coeff"])
    p.setdefault("filter_name", "custom")
    p.setdefault("exposure_time", 1.0)
    err = None if interf.variance is None else np.sqrt(np.asarray(interf.variance.value, float))
    return orb.fft.RealInterferogram(np.asarray(interf.signal.value, float), err=err, params=p)


def spectrum_to_orb(spec, **params):
    """Spectrum de l'ETC -> objet ORB (voir le docstring du module). params : paramètres ORB
    ajoutés ou remplacés (ex. filter_name, nm_laser)."""
    orb = _import_orb()
    info = spec.meta.get("orb") or {}
    if "interferogram" in info:
        p = dict(info.get("params", {}))
        p.update(params)
        return interferogram_to_orb(info["interferogram"], p).get_spectrum(mertz=True)
    sigma = (1 / spec.wavelength.to(u.cm)).to_value(u.cm**-1)
    order = np.argsort(sigma)
    sigma, flux = sigma[order], np.asarray(spec.flux.value, float)[order]
    axis = np.linspace(sigma[0], sigma[-1], sigma.size)
    data = np.interp(axis, sigma, flux)
    err = None
    if "noise" in spec.meta:
        err = np.interp(axis, sigma, np.asarray(u.Quantity(spec.meta["noise"]).value, float)[order])
    p = dict(filter_name="custom", filter_cm1_min=float(axis[0]), filter_cm1_max=float(axis[-1]))
    p.update(params)
    return orb.core.Cm1Vector1d(data, err=err, axis=axis, params=p)
