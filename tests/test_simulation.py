"""Tests de etc.simulation (sans ORB, sauf test_orb_* sautés si ORB est absent)."""
import warnings
from pathlib import Path

import numpy as np
import pytest
import matplotlib
matplotlib.use("Agg")

from etc.simulation import Simulation, apply_overrides, load_config, list_presets

FILTRE = Path("~/Astro/Instrumentation/THÉSÉE/filter_SN23.hdf5").expanduser()
need_filter = pytest.mark.skipif(not FILTRE.exists(), reason="filtre THÉSÉE absent")


def test_presets_et_heritage():
    assert {"thesee", "sitelle", "thesee_stepscan"} <= set(list_presets())
    c = load_config("sitelle")
    assert c["instrument"]["name"] == "SITELLE" and c["observation"]["exposure_h"] == 3.0


def test_surcharges():
    c = load_config("thesee")
    c2 = apply_overrides(c, exposure_h=5, R=5000, detector="em", target="planetary_nebula",
                         oiii=1e-15, detector__dark=0.002, sky="omm_zenith", mode={"scan": "step"})
    assert c2["observation"]["exposure_h"] == 5 and c2["instrument"]["R"] == 5000
    assert c2["detector"]["mode"] == "em" and c2["detector"]["dark"] == 0.002
    assert c2["target"]["type"] == "planetary_nebula" and c2["target"]["oiii"] == 1e-15
    assert c2["sky"]["airmass"] == 1.0 and c2["mode"]["scan"] == "step"
    assert c["observation"]["exposure_h"] == 3.0          # l'original n'est pas modifié
    with pytest.raises(KeyError):
        apply_overrides(c, nimporte_quoi=1)


def test_filtre_creneau_sur_sitelle():
    sim = Simulation("sitelle", filter=[645, 685], exposure_h=1, seed=0)
    sim.run()
    assert sim.band == (6450.0, 6850.0) and sim.snr["Halpha"] > 50


def test_sitelle_run_et_snr():
    sim = Simulation("sitelle", seed=1)
    spec = sim.run()
    assert spec.flux.size == sim.spectrum_model.flux.size
    assert set(sim.snr) == {"[NII]6548", "Halpha", "[NII]6583", "[SII]6717", "[SII]6731"}
    assert 150 < sim.snr["Halpha"] < 300                     # 213 au 2026-12-11
    # sans bruit de lecture, SNR ∝ √T (avec lecture, le gain est un peu plus grand)
    s1 = Simulation("sitelle", read_noise=0, exposure_h=3).snr["Halpha"]
    s2 = Simulation("sitelle", read_noise=0, exposure_h=12).snr["Halpha"]
    assert s2 / s1 == pytest.approx(2.0, rel=0.02)
    assert Simulation("sitelle", exposure_h=12).snr["Halpha"] / sim.snr["Halpha"] > 2.0


def test_bruit_coherent_avec_snr():
    """L'écart-type du bruit simulé par bin = bruit annoncé (meta['noise'])."""
    sim = Simulation("sitelle", seed=5)
    s = sim.run()
    d = s.flux.value - sim.spectrum_model.flux.value
    assert np.std(d) == pytest.approx(float(s.meta["noise"][0].value), rel=0.15)


@need_filter
def test_thesee_continu_et_plot():
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sim = Simulation("thesee", detector="em", seed=1)
        sim.run()
    assert "[OIII]5007" in sim.snr and "Halpha" in sim.snr and "[OI]6300" not in sim.snr
    fig = sim.plot()
    assert len(fig.axes) == 3  # interférogramme + 2 segments (SN2, SN3)
    assert "SNR" in sim.summary()


def test_orb_conversion_et_fit():
    pytest.importorskip("orb.fft")
    sim = Simulation("sitelle", seed=1)
    spec = sim.run()
    o = spec.convert_to_orb()
    assert type(o).__name__ == "RealSpectrum" and o.params["order"] == 8
    # même spectre qu'ORB recalcule à partir de l'interférogramme
    m = sim.spectrum_model.convert_to_orb()
    sig = 1e8 / 6562.8
    i = int(np.argmin(np.abs(np.asarray(m.axis.data, float) - sig)))
    lam = sim.spectrum_model.wavelength.value
    j = int(np.argmin(np.abs(lam - 6562.8)))
    assert m.data.real[i - 3:i + 4].max() == pytest.approx(sim.spectrum_model.flux.value[j - 3:j + 4].max(), rel=1e-6)
    fit = sim.fit_orb(noisy=False)
    f = np.asarray(fit["flux"], float)
    k = list(sim.snr).index("Halpha")
    assert f[k] > 0 and abs(float(fit["velocity"][0])) < 2.0


def test_courbes_de_throughput():
    sim = Simulation("thesee", seed=0)
    c = sim.throughput_curves()
    i = np.argmin(abs(c["lambda_nm"] - 656.3))
    assert set(c) >= {"telescope", "optique", "qe", "filtre", "total"}
    assert abs(c["total"][i] - c["telescope"][i] * 0.634 * 0.885 * c["filtre"][i]) < 0.01
    assert 0.80 < c["telescope"][i] < 0.84                  # miroir du CFHT au carré à Hα
    # un nombre remplace une courbe, et le scalaire throughput s'y ajoute
    sim2 = Simulation("thesee", curves={"telescope": 0.5}, instrument__throughput=0.5)
    c2 = sim2.throughput_curves()
    assert abs(c2["total"][i] - 0.25 * 0.634 * 0.885 * c2["filtre"][i]) < 0.01
    c3 = Simulation("thesee", curves=None).throughput_curves()
    assert set(c3) == {"lambda_nm", "filtre", "total"}


@need_filter
def test_me_curves_thesee():
    """EM(λ) = scalaire × courbes de me_curves (4RT de la séparatrice de SpIOMM par défaut)."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sim = Simulation("thesee")
        nu = Simulation("thesee", me_curves=None)
    assert "separatrice" in sim.me_curves
    em = sim.modulation_efficiency([470.0, 590.0])
    assert em == pytest.approx([0.90 * 0.998042, 0.90 * 0.981161], rel=1e-4)
    assert nu.modulation_efficiency([600.0]) == pytest.approx([0.90])
    assert sim.snr["Halpha"] < nu.snr["Halpha"]              # 4RT < 1 : SNR un peu plus bas
    assert sim.plot_throughput() is not None
    assert "separatrice" not in Simulation("sitelle").me_curves   # SITELLE garde l'EM d'ORB


@need_filter
def test_continu_de_la_cible():
    """Le continu de la cible ajoute du bruit (multiplex) sans changer le signal des raies."""
    s0 = Simulation("thesee", seed=0, halpha=1e-16)
    s0.run()
    s1 = Simulation("thesee", seed=0, halpha=1e-16, continuum_ab=20.0)
    s1.run()
    assert s1.snr["Halpha"] < 0.8 * s0.snr["Halpha"]
    s2 = Simulation("thesee", seed=0, halpha=1e-16, continuum_ab=30.0)   # négligeable
    s2.run()
    assert s2.snr["Halpha"] == pytest.approx(s0.snr["Halpha"], rel=0.01)


@need_filter
def test_preset_cmos_stepscan_replie():
    """CMOS en step-scan : un filtre étroit replie à un ordre élevé, donc peu de pas (peu de lectures)."""
    large = Simulation("thesee_cmos", seed=0)
    large.run()
    etroit = Simulation("thesee_cmos", seed=0, filter=[655, 668])
    etroit.run()
    assert etroit.results["timing"]["order"] > large.results["timing"]["order"] >= 8
    assert etroit.results["timing"]["n_steps"] < 0.5 * large.results["timing"]["n_steps"]
    # le bruit de lecture compte : 1,6 e⁻ coûte du SNR par rapport à 0 e⁻
    zero = Simulation("thesee_cmos", seed=0, read_noise=0.0, dark=0.0)
    zero.run()
    assert large.snr["Halpha"] < zero.snr["Halpha"]
