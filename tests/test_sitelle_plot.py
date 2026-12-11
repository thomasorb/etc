import numpy as np
import astropy.units as u
import matplotlib
matplotlib.use("Agg")

from etc import sitelle

LAM = np.linspace(640, 690, 500) * u.nm


def test_plot_retourne_les_courbes_et_le_meme_total():
    t = sitelle.transmission("SN3", LAM)
    out = sitelle.transmission("SN3", LAM, plot=True)
    assert np.allclose(out["total"], t)
    prod = np.prod([v for k, v in out.items() if k != "total"], axis=0)
    assert np.allclose(prod, t)


def test_plot_respecte_les_options():
    out = sitelle.transmission("SN3", LAM, plot=True, include_atmosphere=False, include_telescope=False)
    assert not any(k.startswith(("atmosphère", "télescope")) for k in out)
    assert np.allclose(out["total"], sitelle.transmission("SN3", LAM, include_atmosphere=False,
                                                          include_telescope=False))
    out = sitelle.transmission("SN3", LAM, plot=True, include_me=True, cameras=1)
    assert np.allclose(out["total × EM"], out["total"] * sitelle.modulation_efficiency(LAM))
    assert np.allclose(out["total"], sitelle.transmission("SN3", LAM) / 2)


def test_sans_plot_comportement_inchange():
    t = sitelle.transmission("SN3", LAM, airmass=1.3)
    ref = (sitelle.curve("optics_SN3", LAM) * sitelle.curve("filter_SN3", LAM)
           * 0.5 * (sitelle.curve("QE_cam1", LAM) + sitelle.curve("QE_cam2", LAM))
           * sitelle.curve("mirror_CFHT", LAM) ** 2 * sitelle.atmosphere(LAM, 1.3))
    assert np.allclose(t, ref)
