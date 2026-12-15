"""ORB, seule source des données d'instrument : l'ETC lit les mêmes fichiers et reproduit
le modèle photométrique d'ORB (orb.photometry.Photometry)."""
import numpy as np
import astropy.units as u
import pytest

orb_photometry = pytest.importorskip("orb.photometry")

from etc import orb_data, sitelle
from etc.simulation import Simulation
from etc.telescope import Telescope


def _band(p):
    t = p.get_unmodulated_transmission()
    lam = np.asarray(1e7 / t.axis.data, float) * u.nm
    ok = t.data > 0.05 * np.nanmax(t.data)
    return t, lam, ok


@pytest.mark.parametrize("filt", ["SN1", "SN2", "SN3", "C2"])
def test_sitelle_egal_orb_photometry(filt):
    p = orb_photometry.Photometry(filt, 0, "sitelle", airmass=1.2)
    t, lam, ok = _band(p)
    etc_t = sitelle.transmission(filt, lam, airmass=1.2)
    assert np.max(np.abs(etc_t[ok] / t.data[ok] - 1)) < 1e-4
    me = p.get_modulation_efficiency().data
    assert np.max(np.abs(sitelle.modulation_efficiency(lam)[ok] / me[ok] - 1)) < 1e-5


def test_surfaces_collectrices():
    # OMM : manuel de 1997, ouverture utile 157,5 cm et baffle central 73,7 cm
    omm = np.pi / 4 * (157.5**2 - 73.7**2)
    assert Telescope.from_orb("thesee").collecting_area.to_value(u.cm**2) == pytest.approx(omm, rel=1e-4)
    assert Simulation("thesee").telescope.collecting_area.to_value(u.cm**2) == pytest.approx(15217)
    assert Simulation("sitelle").telescope.collecting_area.to_value(u.m**2) == pytest.approx(8.17)
    assert Simulation("thesee", area_m2=2.0).telescope.collecting_area.to_value(u.m**2) == 2.0


def test_courbes_thesee_egales_orb_photometry():
    """Télescope, optique et filtre de THÉSÉE : les mêmes que orb.photometry (instrument thesee)."""
    sim = Simulation("thesee")
    p = orb_photometry.Photometry("SN23", 0, "thesee")
    lam_nm = np.asarray(1e7 / p.cm1_axis.data, float)
    ok = (lam_nm > 490) & (lam_nm < 680)
    c = sim.throughput_curves()
    for etc_name, orb_term in [("telescope", "telescope"), ("optique", "optics"), ("filtre", "filter")]:
        etc_v = np.interp(lam_nm[ok], c["lambda_nm"], c[etc_name])
        orb_v = p.get_transmission(orb_term).data[ok]
        good = orb_v > 0.05
        assert np.max(np.abs(etc_v[good] / orb_v[good] - 1)) < 2e-3, etc_name


def test_extinction_megantic():
    sim = Simulation("thesee")
    assert sim.extinction([500.0, 656.3]) == pytest.approx([0.22, 0.15])
    # mêmes raies atténuées que l'ancien modèle [0,15, 0,22]
    sim2 = Simulation("thesee", sky={"extinction": [0.15, 0.22]})
    assert [f for _, _, f in sim.target_lines()] == pytest.approx([f for _, _, f in sim2.target_lines()])


def test_camera_hnu1024():
    sim = Simulation("thesee")                         # modèle alpha, comptage de photons
    det = sim.instrument.detector
    assert det.dark_current.value == pytest.approx(7e-5)
    assert det.cic == pytest.approx(0.0015)
    assert det.pc_efficiency == pytest.approx(0.91)
    assert det.frame_time.to_value(u.s) == pytest.approx(1 / 16.7)
    assert Simulation("thesee", model="gamma").instrument.detector.dark_current.value == pytest.approx(0.002)
    assert Simulation("thesee", detector="ccd").instrument.detector.bias_noise.value == pytest.approx(3.0)
    assert orb_data.camera_value("hnu1024", "CIC", "omega") == pytest.approx(0.003)


def test_spec_orb():
    lam = np.array([500.0, 656.3])
    assert orb_data.resolve("orb:OPTICS_FILE", "thesee") == ("SPIOMM.optics.hdf5", 1.0)
    assert orb_data.resolve("orb:MIR_TRANSMISSION_FILE^2", "thesee") == ("CFHT.mir_trans.hdf5", 2.0)
    r = orb_data.curve("orb:CFHT.mir_trans.hdf5", lam)
    assert orb_data.curve("orb:MIR_TRANSMISSION_FILE^2", lam, "thesee") == pytest.approx(r**2)
