"""Tests du modèle de super-pixel (niches/c1/camera_model.py)."""
import sys
from pathlib import Path
import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "niches" / "c1"))
import camera_model as cm  # noqa: E402

CAT = cm.load_catalog()


def test_ccd_onchip_read_noise_paid_once():
    cam = CAT["andor_ikonl936"]
    for n in (1, 2, 4):
        sp = cm.superpixel(cam, "conv", n, cam["conv"]["speeds"][0])
        assert sp.rn == pytest.approx(cam["conv"]["speeds"][0]["rn_e"])
        assert sp.dark == pytest.approx(cam["dark"] * n * n)


def test_cmos_digital_sum_gives_n_rn():
    cam = CAT["qhy600_imx455"]
    for n in (1, 3, 14):
        sp = cm.superpixel(cam, "conv", n)
        assert sp.rn == pytest.approx(n * cam["cmos"]["rn_e"])
        assert sp.t_read == pytest.approx(cam["cmos"]["t_read_full_s"])


def test_binning_speeds_up_ccd_readout():
    cam = CAT["nuvu_hnu1024"]
    sp = cam["conv"]["speeds"][0]
    t1 = cm.superpixel(cam, "conv", 1, sp).t_read
    t4 = cm.superpixel(cam, "conv", 4, sp).t_read
    assert t1 == pytest.approx(10.49, rel=0.01)          # 1024² à 100 kHz (+ transferts)
    assert t4 < t1 / 10


def test_cic_serial_parallel_split():
    cam = CAT["nuvu_hnu1024"]
    ser = cm.superpixel(cam, "pc", 2, cic_par_frac=0.0).cic
    par = cm.superpixel(cam, "pc", 2, cic_par_frac=1.0).cic
    assert ser == pytest.approx(cam["cic"])
    assert par == pytest.approx(4 * cam["cic"])


def test_nuvu_full_frame_rate():
    sp = cm.superpixel(CAT["nuvu_hnu1024"], "pc", 1)
    assert sp.fps_max == pytest.approx(16.7)


def test_field_and_scale():
    fx, fy, f = cm.field_arcmin(CAT["nuvu_hnu1024"])
    assert f == pytest.approx(6.1, abs=0.1)
    assert cm.pixel_arcsec(CAT["nuvu_hnu1024"]) == pytest.approx(0.36, abs=0.01)
    assert cm.field_arcmin(CAT["andor_ikonl936"])[2] == pytest.approx(12.0)


def test_pc_efficiency_matches_earlier_numbers():
    sp = cm.superpixel(CAT["nuvu_hnu1024"], "pc", 1, cic_par_frac=1.0)
    sp.cic = 0.002 + 0.0004 / 16.7
    assert cm.pc_efficiency(0.04, sp) == pytest.approx(0.846, abs=0.002)
    assert cm.pc_efficiency(0.76, sp) == pytest.approx(0.629, abs=0.002)
