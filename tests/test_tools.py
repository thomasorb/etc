"""Tests of etc.tools (mission planning). Offline except the catalogue-based tests, which use
the packaged catalogue (etc/data/catalogs/targets.ecsv) and are skipped without it."""
import datetime as dt
import warnings

import numpy as np
import pytest
import astropy.units as u
import matplotlib
matplotlib.use("Agg")

pytest.importorskip("orb.core")

from etc import tools, orb_data
from etc.fts import FixedRateDetector
from etc.detector import Detector

D = dt.date
NGC7635 = ("NGC 7635", "23h20m48.3s +61d12m06s")     # given with coordinates: no network


def test_parse_dates():
    assert tools.parse_dates("26/11/30") == (D(2026, 11, 30), D(2026, 11, 30))
    assert tools.parse_dates("2026-11-30") == (D(2026, 11, 30), D(2026, 11, 30))
    assert tools.parse_dates("26/11") == (D(2026, 11, 1), D(2026, 11, 30))
    assert tools.parse_dates("26/12") == (D(2026, 12, 1), D(2026, 12, 31))
    assert tools.parse_dates("2027") == (D(2027, 1, 1), D(2027, 12, 31))
    assert tools.parse_dates("27") == (D(2027, 1, 1), D(2027, 12, 31))
    assert tools.parse_dates(("26/11/20", "27/01")) == (D(2026, 11, 20), D(2027, 1, 31))
    assert tools.parse_dates("26/11/01..26/11/10") == (D(2026, 11, 1), D(2026, 11, 10))
    assert tools.parse_dates(D(2026, 5, 4)) == (D(2026, 5, 4), D(2026, 5, 4))
    with pytest.raises(ValueError):
        tools.parse_dates("26/12/01..26/11/01")


def test_cube_params_thesee_defaults():
    sim = tools.get_cube_params("thesee", verbose=False)
    p = sim.cube_params
    c = sim.config
    pix = orb_data.config_value("thesee", "PIXSCALE", float)
    assert c["instrument"]["pixel_arcsec"] == pix
    assert c["instrument"]["element_arcsec"] == pytest.approx(4 * pix)   # 4 x 4 native pixels
    assert sim.instrument.binning == 4
    assert c["sky"]["airmass"] == 1.2 and c["detector"]["mode"] == "pc"
    assert p.observation_mode == "continuous" and p.npass == 2 and p.oversampling == 4
    assert p.frame_rate_hz == pytest.approx(16.7)
    assert p.nyquist_step_nm == pytest.approx(p.step_nm * 4)
    # one pass covers the n samples: velocity x pass duration = n x step
    assert p.scan_velocity_nm_s * p.pass_duration_s == pytest.approx(p.step_nb * p.step_nm)
    assert p.opd_max_nm - p.opd_min_nm == pytest.approx((p.step_nb - 1) * p.step_nm)
    corr = 1 / np.cos(np.radians(p.theta_center_deg))
    assert p.step_axis_nm == pytest.approx(p.step_nm * corr)
    assert p.frames_per_sample == pytest.approx(16.7 * p.sample_time_pass_s)
    assert p.resolution["Halpha"] == pytest.approx(3500, rel=1e-3)
    assert "scan velocity" in p.report()


def test_npass_changes_velocity_not_snr():
    s1 = tools.get_cube_params("thesee", 3500, "SN23", 1, npass=1, verbose=False, seed=0)
    s2 = tools.get_cube_params("thesee", 3500, "SN23", 1, npass=2, verbose=False, seed=0)
    assert s2.cube_params.scan_velocity_nm_s == pytest.approx(2 * s1.cube_params.scan_velocity_nm_s)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        assert s1.snr["Halpha"] == pytest.approx(s2.snr["Halpha"])
    # the camera runs at a fixed rate: fractional number of frames per sample
    fr = s1.results["frames"]
    assert fr["cadence_hz"] == pytest.approx(16.7)
    assert fr["frames_per_step"] == pytest.approx(16.7 * s1.cube_params.sample_time_s)


def test_frame_rate_limits():
    with pytest.raises(ValueError):
        tools.get_cube_params("thesee", frame_rate=10, verbose=False)
    sim = tools.get_cube_params("thesee", frame_rate=25, verbose=False)
    assert sim.cube_params.frame_rate_hz == 25
    # too fast a scan: warning in the report
    sim = tools.get_cube_params("thesee", 3500, "SN23", 0.25, npass=4, verbose=False)
    assert sim.cube_params.frames_per_sample < 1 and sim.cube_params.warnings


def test_overrides_and_aliases():
    sim = tools.get_cube_params("thesee", 5000, "SN3", 1, observation_mode="step", camera_mode="em",
                                airmass=1.1, target="planetary_nebula", oiii=1e-15, verbose=False)
    c = sim.config
    assert c["sky"]["airmass"] == 1.1 and c["target"]["type"] == "planetary_nebula"
    assert c["mode"]["scan"] == "step" and c["detector"]["mode"] == "em"
    assert c["instrument"]["band_nm"] is None and sim.band[0] > 6000       # SN3 band, not SN23
    assert sim.cube_params.npass == 1 and sim.cube_params.scan_velocity_nm_s is None
    sim = tools.get_cube_params("thesee", exposition_time=2, observation_mode="continous", verbose=False)
    assert sim.config["observation"]["exposure_h"] == 2
    sim = tools.get_cube_params("thesee", exposure_time=90 * u.min, verbose=False)
    assert sim.config["observation"]["exposure_h"] == pytest.approx(1.5)


def test_sitelle_step_matches_orb():
    p = tools.get_cube_params("sitelle", verbose=False).cube_params
    info = orb_data.filter_info("SN3")
    assert p.order == info["order"]
    assert p.step_axis_nm == pytest.approx(info["step_nm"], rel=1e-6)     # ORB nominal step


def test_compare_targets():
    sim = tools.get_cube_params("thesee", 3500, "SN23", 1, verbose=False)
    tab = tools.compare_targets(sim, {"a": dict(target="hii_region", halpha=1e-15),
                                      "b": dict(target="hii_region", halpha=4e-15)})
    assert list(tab["scenario"]) == ["a", "b"]
    assert tab["Halpha"][1] > 2 * tab["Halpha"][0]


def test_fixed_rate_detector():
    det = FixedRateDetector.from_detector(Detector(cic=0.001, frame_time=1 * u.s), 16.7)
    assert det.n_frames(0.3 * u.s) == pytest.approx(0.3 * 16.7)


def test_ephemeris_one_night():
    e = tools.get_target_ephemeris("omm", "26/11/30", NGC7635, plot=False)
    X = e.table["airmass NGC 7635"]
    dark = e.table["sun_alt"] < -18
    # NGC 7635 transits in astronomical night on 2026-11-30 at OMM
    alt_max = 90 - abs(45.455 - 61.2017)
    assert X[dark].min() == pytest.approx(1 / np.sin(np.radians(alt_max)), rel=2e-3)
    assert "best airmass" in e.summary()


def test_ephemeris_month_and_year():
    e = tools.get_target_ephemeris("omm", "26/11", [NGC7635, ("M1", "05h34m31.9s +22d00m52s")],
                                   plot=False)
    assert len(e.table) == 2 * 30
    t = e.table[e.table["target"] == "NGC 7635"]
    assert np.all(t["hours"] > 5) and np.all(t["airmass_mean"] <= 1.5)
    assert np.all(t["hours"] <= t["dark_hours"] + 1e-6)
    e.plot()
    e = tools.get_target_ephemeris("maunakea", "2027", NGC7635, plot=False)
    assert len(e.table) == 365


need_catalog = pytest.mark.skipif(not tools.CATALOG_PATH.exists(), reason="no target catalogue")


@need_catalog
def test_targets_list():
    tab = tools.get_targets_list("omm", "26/11/30")
    assert len(tab) > 50
    assert np.all(tab["airmass_min"] <= 1.5) and np.all(tab["size_arcmin"] >= 1.0)
    assert set(tab["type"]) <= {"HII", "PN", "SNR", "GAL"}
    assert "Sh2-162" in tab["name"]                    # NGC 7635, the Bubble nebula
    hii = tools.get_targets_list("omm", "26/11", types="HII", min_size=10)
    assert set(hii["type"]) == {"HII"} and np.all(hii["size_arcmin"] >= 10)
    # catalogue names resolve offline
    assert tools.resolve_target("Sh2-162")[1].dec.deg == pytest.approx(61.2, abs=0.3)
