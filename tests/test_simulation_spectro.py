"""Simulation en mode spectrographe (instrument.kind: spectrograph, préréglage lvm)."""

import warnings

import numpy as np
import pytest

from etc.simulation import Simulation

warnings.filterwarnings("ignore")

# NGC 891 (DIG extraplanaire), scène de ~/Astro/Poste ULaval/code_etc/niches
# (Hα = 3 R, [NII]/Hα = 0.5, [SII]/Hα = 0.4), en erg/s/cm²/arcsec².
N891 = {"Halpha": 1.6984e-17, "[NII]6583": 8.4655e-18, "[NII]6548": 2.8852e-18,
        "[SII]6717": 3.8502e-18, "[SII]6731": 2.7821e-18}


def lvm(lines, exposure_h, **kw):
    return Simulation("lvm", target={"type": "lines", "lines": lines, "sigma_kms": 20},
                      exposure_h=exposure_h, seed=0, **kw)


def test_lvm_channels():
    sim = Simulation("lvm")
    assert sim.kind == "spectrograph"
    assert len(sim.channels) == 3
    # canaux contigus, coupés au milieu des recouvrements
    for a, b in zip(sim.channels, sim.channels[1:]):
        assert a["hi"] == pytest.approx(b["lo"])
    assert "spectrographe" in repr(sim)


def test_lvm_run_and_summary():
    sim = Simulation("lvm", seed=1)
    sim.run()
    r = sim.results
    assert r["timing"]["n_exposures"] == 1
    assert all(np.isfinite(v) and v > 0 for v in r["snr"].values())
    assert r["snr"]["Halpha"] > 50
    assert isinstance(sim.summary(), str)


def test_lvm_snr_scales_as_sqrt_t():
    """Tout le bruit (photons, ciel, lecture par pose de 900 s, sombre) croît
    comme T : le SNR doit doubler quand T est multiplié par 4."""
    a = lvm(N891, 0.25); a.run()
    b = lvm(N891, 1.0); b.run()
    assert b.results["timing"]["n_exposures"] == 4
    for k in ("Halpha", "[SII]6717"):
        assert b.results["snr"][k] / a.results["snr"][k] == pytest.approx(2.0, rel=0.01)


@pytest.mark.xfail(strict=True, reason=(
    "Écart A11 connu (voir tests/test_verif_etc.py) : SNR 3,6 au lieu de 5 ; "
    "l'ancien calcul de compare_niches_v2 donne 3,3."))
def test_lvm_published_depth():
    """LVM : 5σ = 6e-18 erg/s/cm²/arcsec² en Hα en 900 s par fibre de 35,3″
    (Drory et al. 2024, arXiv:2405.01637, sec. V.1). Tolérance 20 %."""
    sim = lvm({"Halpha": 6e-18}, 0.25)
    sim.run()
    assert sim.results["snr"]["Halpha"] == pytest.approx(5.0, rel=0.2)


def test_lvm_reproduces_niches_v2():
    """compare_niches_v2 (niches/v2/niches_v2.csv) : NGC 891 avec LVM atteint
    SNR 5 sur [SII]6716+6731 (somme, ajustement conjoint) en 2973 s.
    Simulation donne 4.95 au même temps (écart 1 %)."""
    from etc.snr import line_snr_fit
    from etc.common import crop_to_bandwidth
    import astropy.units as u
    sim = lvm(N891, 2973 / 3600)
    sim.run()
    r = sim.results
    obs = r["spectrum_model"]
    ch = next(c for c in sim.channels if c["lo"] <= 6724 <= c["hi"])
    lam = obs.wavelength.to_value(u.AA)
    m = (lam >= ch["lo"]) & (lam <= ch["hi"])
    seg = crop_to_bandwidth(obs, (ch["lo"] * u.AA, ch["hi"] * u.AA))
    seg.meta["noise"] = obs.meta["noise"][m]
    tp = [r["templates"]["[SII]6717"], r["templates"]["[SII]6731"]]
    snr = line_snr_fit(seg, tp, [ch["ins"].fwhm_at(6724 * u.AA)] * 2)
    assert snr == pytest.approx(5.0, rel=0.03)


def test_spectrograph_errors():
    sim = Simulation("lvm")
    with pytest.raises(NotImplementedError):
        sim.fit_orb()
    with pytest.raises(ValueError):
        Simulation("thesee", instrument={"kind": "prisme"})
