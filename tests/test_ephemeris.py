"""etc.ephemeris : sites, cibles, observabilité, tableaux et figures (rapide : pas de 30 min)."""

import warnings

import matplotlib
matplotlib.use("Agg")
import numpy as np
import pytest
import astropy.units as u
from astropy.coordinates import AltAz, SkyCoord, get_body
from astropy.time import Time

from etc.ephemeris import (Ephemeris, MoonConstraint, Site, night_track, plot_night,
                           resolve, resolve_many)

warnings.filterwarnings("ignore")


@pytest.fixture(scope="module")
def omm():
    return Ephemeris(year=2027, step=30 * u.min)


def test_default_site_is_omm(omm):
    assert omm.site == Site.omm()
    assert 2500 < omm.dark_hours_per_year < 3300


def test_fast_altitudes_match_astropy(omm):
    """L'interpolation et la formule sin h donnent l'AltAz d'astropy à 0,05° près."""
    i = np.linspace(0, len(omm.mjd) - 1, 40).astype(int)
    fr = AltAz(obstime=Time(omm.mjd[i], format="mjd"), location=omm.site.location)
    c = SkyCoord("20h51m +30d40m")
    v = omm.visibility(c, 0 * u.deg)
    assert np.abs(v.alt[i] - c.transform_to(fr).alt.deg).max() < 0.05
    moon = get_body("moon", fr.obstime, location=omm.site.location).transform_to(fr).alt.deg
    assert np.abs(omm.moon_alt.value[i] - moon).max() < 0.05


def test_sites():
    assert Site.cfht() == Site.maunakea()
    s = Site.at(-30.2407, -70.7366, 2200, name="Tololo")
    assert s.location.lat.deg == pytest.approx(-30.2407)
    assert Site.at(10, 20).tz_hours == pytest.approx(20 / 15)
    with pytest.raises(ValueError):
        Site.from_name("observatoire qui n'existe pas")


def test_resolve_offline():
    name, c = resolve("ngc891")
    assert name == "NGC 891" and c.dec.deg == pytest.approx(42.35, abs=0.01)
    assert resolve("312.75 30.67")[1].ra.deg == pytest.approx(312.75)
    assert resolve(("W4", "2h45m +61d"))[0] == "W4"
    assert [n for n, _ in resolve_many({"a": "1h +10d", "b": "2h +20d"})] == ["a", "b"]
    assert len(resolve_many(SkyCoord([10, 20] * u.deg, [30, 40] * u.deg))) == 2


def test_southern_site_sees_south():
    """M42 (Déc. -5,4°) culmine à 70,8° à Paranal et 39,2° à l'OMM."""
    par = Ephemeris(Site.paranal(), year=2027, step=30 * u.min)
    assert par.visibility("M42").max_altitude() == pytest.approx(90 - 24.627 + 5.391, abs=0.5)
    assert Ephemeris(year=2027, step=30 * u.min).visibility("M42").max_altitude() < 40


def test_plan_and_monthly(omm):
    tab = omm.plan(["M31", ("Virgo", "12h36m50s +13d10m")], t_block=3 * u.h)
    assert list(tab["cible"]) == ["M31", "Virgo"]
    assert "nuits_bloc_3h" in tab.colnames
    assert tab["alt_max_deg"][0] == pytest.approx(90 - 45.455 + 41.27, abs=0.5)
    assert "oct." in tab["saison"][0] and "juin" not in tab["saison"][0]
    m = omm.monthly_table(["M31"])
    assert m["oct."][0] > 8 and m["avr."][0] == 0


def test_moon_constraint_reduces_time(omm):
    a = omm.visibility("M31").hours_per_year()
    b = omm.visibility("M31", moon=MoonConstraint()).hours_per_year()
    assert 0.4 * a < b < 0.9 * a


def test_night_track():
    tr = night_track(["M31"], "2027-10-15")
    dark = tr["hour"][tr["sun_alt"] < -18]
    assert -6 < dark.min() < -5 and 4 < dark.max() < 5      # nuit astronomique ~18h40-04h20 HNE
    k = np.argmax(tr["targets"]["M31"])
    assert -1.6 < tr["hour"][k] < -0.7                      # passage au méridien ~23h
    assert 0 <= tr["moon_illumination"] <= 1


def test_plots(omm):
    v = omm.visibility("Cygnus Loop")
    v.plot_map(); v.plot_hours(3 * u.h)
    plot_night(["M31", "M33"], "2027-10-15", site=Site.maunakea())
    omm.plot_night(["M31"], "2027-10-15")
