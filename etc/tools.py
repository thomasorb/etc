"""
Mission planning tools built on the ETC: cube (servo) parameters, target ephemeris
and lists of observable targets.

    from etc import tools

    sim = tools.get_cube_params("thesee", 3500, "SN23", 3)       # prints the servo parameters
    sim.set(target="planetary_nebula", oiii=1e-15).run()            # ready-to-run Simulation
    tools.compare_targets(sim)                                      # SNR for several kinds of region

    tools.get_target_ephemeris("omm", "26/11/30", "NGC7635")        # airmass during one night
    tools.get_target_ephemeris("omm", "26/11", "NGC7635")           # nightly airmass over a month
    tools.get_targets_list("omm", "26/11/30")                       # observable extended targets

Defaults come from the instrument (or site) name only, as in `Simulation`: "thesee" means
the OMM 1.6 m, the OMM reference sky, the Nüvü HNü 1024 in photon counting, continuous
scan, the SN23 filter and a 1.43" spatial element (4 x 4 native pixels). Every default can
be overridden by keyword, and any other keyword is passed to `Simulation` as an override
(``airmass=1.1``, ``detector__dark=0.002``, ``sky="omm_zenith"``...).

Dates (`parse_dates`): "YY/MM/DD" or "YYYY-MM-DD" (one night, the night that starts on
that evening), "YY/MM" (a month), "YY" or "YYYY" (a year), a (start, end) tuple or
"start..end" (inclusive range of nights).

Target catalogue: etc/data/catalogs/targets.ecsv, built once by `build_target_catalog()`
from VizieR (Sharpless HII regions, Acker PNe with Cahn et al. Hβ fluxes, Green SNRs,
RC3 galaxies) and the Finkbeiner (2003) Hα all-sky map through SkyView. See
docs/tools.md.
"""

from __future__ import annotations

import concurrent.futures
import dataclasses
import datetime as _dt
import io
import re
import warnings
from pathlib import Path

import numpy as np
import astropy.units as u
from astropy.coordinates import SkyCoord, TETE
from astropy.table import Table
from astropy.time import Time

from . import ephemeris as _eph
from . import orb_data
from .constants import LAMBDA_HALPHA, LAMBDA_OIII
from .fts import resolution_table
from .simulation import Simulation, _rayleigh_to_sb, load_config

# Lowest camera frame rate allowed in photon counting / EM mode (images/s).
FRAME_RATE_MIN = 16.7

CATALOG_PATH = Path(__file__).parent / "data" / "catalogs" / "targets.ecsv"

# ----------------------------------------------------------------------
# Instrument defaults (the only thing a user has to name)
# ----------------------------------------------------------------------
# preset         : Simulation preset (etc/data/simulation/<preset>.yaml)
# site           : observing site (see SITES)
# sim            : Simulation overrides applied before the user's keywords
# pixel          : "orb" -> native pixel scale from ORB (PIXSCALE), or a number (arcsec)
# element_pixels : spatial element = element_pixels x element_pixels native pixels
INSTRUMENTS = {
    "thesee": dict(preset="thesee", site="omm",
                   sim=dict(sky="omm_reference", airmass=1.2),
                   pixel="orb", element_pixels=4,
                   R=None, filter=None, exposure_time=3.0, observation_mode="continuous",
                   camera_mode="pc", npass=2, oversampling=4),
    "sitelle": dict(preset="sitelle", site="maunakea",
                    sim=dict(airmass=1.2),
                    pixel=None, element_pixels=None,
                    R=None, filter=None, exposure_time=3.0, observation_mode="step",
                    camera_mode="ccd", npass=1, oversampling=None),
}
ALIASES = {"thésée": "thesee", "thesee12": "thesee", "omm": "thesee", "spiomm": "thesee",
           "cfht": "sitelle"}

SITES = {
    "omm": _eph.Site.omm, "thesee": _eph.Site.omm, "spiomm": _eph.Site.omm,
    "maunakea": _eph.Site.maunakea, "cfht": _eph.Site.maunakea, "sitelle": _eph.Site.maunakea,
    "paranal": _eph.Site.paranal,
}

# Probe brightnesses for compare_targets() (erg/s/cm²/arcsec² of the reference line of each
# Simulation target type). They span the range of extended emission-line objects; they are not
# measurements of a given object.
DEFAULT_SCENARIOS = {
    "hii_region Hα=1e-14": dict(target="hii_region", halpha=1e-14),
    "hii_region Hα=1e-15": dict(target="hii_region", halpha=1e-15),
    "hii_region Hα=1e-16": dict(target="hii_region", halpha=1e-16),
    "planetary_nebula [OIII]=1e-14": dict(target="planetary_nebula", oiii=1e-14),
    "planetary_nebula [OIII]=1e-15": dict(target="planetary_nebula", oiii=1e-15),
    "supernova_remnant Hα=1e-15": dict(target="supernova_remnant", halpha=1e-15),
    "supernova_remnant Hα=1e-16": dict(target="supernova_remnant", halpha=1e-16),
}


def _key(name):
    return re.sub(r"[\s_\-]+", "", str(name)).lower()


def instrument_defaults(instrument="thesee"):
    """Default parameters of an instrument (a copy of INSTRUMENTS[name])."""
    k = _key(instrument)
    k = ALIASES.get(k, k)
    if k not in INSTRUMENTS:
        raise ValueError(f"unknown instrument {instrument!r} ({', '.join(INSTRUMENTS)})")
    return dict(INSTRUMENTS[k], name=k, sim=dict(INSTRUMENTS[k]["sim"]))


def get_site(site="omm"):
    """An `etc.ephemeris.Site` from a Site, a site or instrument name (omm, thesee, maunakea,
    cfht, sitelle, paranal), or any name of astropy's site registry."""
    if isinstance(site, _eph.Site):
        return site
    k = _key(site)
    if k in SITES:
        return SITES[k]()
    return _eph.Site.from_name(site)


def _hours(x):
    """Exposure time: plain number = hours, or an astropy Quantity."""
    if isinstance(x, u.Quantity):
        return float(x.to_value(u.h))
    return float(x)


def _scan(mode):
    m = _key(mode)
    if m in ("continuous", "continous", "cont", "c"):
        return "continuous"
    if m in ("step", "stepscan", "s"):
        return "step"
    raise ValueError(f"observation_mode {mode!r}: 'continuous' or 'step'")


# ======================================================================
# 1. Cube parameters
# ======================================================================

@dataclasses.dataclass
class CubeParams:
    """Servo and camera parameters of one cube (see get_cube_params). OPD in nm.

    Two OPD scales are given: the effective OPD at the field centre (the one that sets the
    spectral sampling, used by the ETC) and the OPD along the optical axis (what the servo
    controls), larger by 1 / cos(theta_center)."""
    instrument: str
    observation_mode: str
    camera_mode: str
    filter: str
    band_nm: tuple
    exposure_h: float
    npass: int
    order: int
    oversampling: float
    theta_center_deg: float
    nyquist_step_nm: float
    step_nm: float                 # effective (field centre)
    step_axis_nm: float            # optical axis (servo)
    step_nb: int
    zpd_index: int
    opd_min_nm: float
    opd_max_nm: float
    opd_min_axis_nm: float
    opd_max_axis_nm: float
    sample_time_s: float           # total integration per sample (all passes)
    sample_time_pass_s: float      # integration per sample and per pass
    pass_duration_s: float
    scan_velocity_nm_s: float | None       # effective OPD velocity (continuous)
    scan_velocity_axis_nm_s: float | None  # servo OPD velocity (continuous)
    frame_rate_hz: float | None
    frames_per_sample: float | None        # per pass
    frames_total: float | None
    overhead_per_step_s: float
    overhead_per_cube_s: float
    clock_time_h: float
    resolution: dict
    warnings: list

    def as_dict(self):
        return dataclasses.asdict(self)

    def report(self):
        s = [f"{self.instrument}: {self.observation_mode} scan, camera {self.camera_mode}, "
             f"filter {self.filter} ({self.band_nm[0]:.1f}-{self.band_nm[1]:.1f} nm), "
             f"{self.exposure_h:g} h on target, {self.npass} pass(es)"]
        if self.observation_mode == "continuous":
            s.append(f"Nyquist step: {self.nyquist_step_nm:.2f} nm, oversampling {self.oversampling:g}"
                     f" -> step {self.step_nm:.2f} nm (axis {self.step_axis_nm:.2f} nm)")
        else:
            s.append(f"order {self.order}, step {self.step_nm:.2f} nm (axis {self.step_axis_nm:.2f} nm)")
        s += [f"step_nb: {self.step_nb} (zpd index {self.zpd_index})",
              f"OPD min / max (effective, field centre): {self.opd_min_nm:.0f} / {self.opd_max_nm:.0f} nm",
              f"OPD min / max (optical axis, servo, theta = {self.theta_center_deg:g} deg): "
              f"{self.opd_min_axis_nm:.0f} / {self.opd_max_axis_nm:.0f} nm",
              f"pass duration: {self.pass_duration_s:.1f} s ({self.pass_duration_s / 3600:.3f} h)",
              f"time per {'sample' if self.observation_mode == 'continuous' else 'step'}: "
              f"{self.sample_time_pass_s:.4g} s per pass ({self.sample_time_s:.4g} s total)"]
        if self.scan_velocity_nm_s is not None:
            s.append(f"scan velocity: {self.scan_velocity_axis_nm_s:.2f} nm/s on the axis "
                     f"({self.scan_velocity_axis_nm_s / 1e3:.4f} um/s ; effective {self.scan_velocity_nm_s:.2f} nm/s)")
        if self.frame_rate_hz is not None:
            s.append(f"frame rate: {self.frame_rate_hz:g} im/s, {self.frames_per_sample:.3g} frames per sample "
                     f"and pass, {self.frames_total:.4g} frames per camera")
        s.append(f"overheads: {self.overhead_per_step_s:g} s per step, {self.overhead_per_cube_s:g} s per cube"
                 f" -> clock time {self.clock_time_h:.2f} h")
        s.append("resolution: " + ", ".join(f"R({k}) = {v:.0f}" for k, v in self.resolution.items()))
        s += [f"WARNING: {w}" for w in self.warnings]
        return "\n".join(s)

    def __repr__(self):
        return self.report()


def _theta_center(sim):
    ins = sim.orb_instrument
    if ins is None:
        return 0.0
    try:
        return orb_data.config_value(ins, "OFF_AXIS_ANGLE_CENTER", float)
    except KeyError:
        return 0.0


def cube_params(sim, npass=1):
    """CubeParams of a Simulation (FTS only)."""
    if sim.kind != "fts":
        raise ValueError("cube_params: FTS only")
    ins = sim.instrument
    c = sim.config
    npass = int(npass)
    if npass < 1:
        raise ValueError("npass >= 1")
    order, step, n, zpd = ins.sampling
    st = float(step.to_value(u.nm))
    theta = _theta_center(sim)
    corr = 1.0 / np.cos(np.radians(theta))
    T = float(c["observation"]["exposure_h"]) * 3600.0
    ts = T / n
    tsp = ts / npass
    continuous = ins.scan_mode == "continuous"
    cam = c["detector"]["mode"]
    framed = cam in ("pc", "em")
    f = float(ins.fps_max) if framed else None
    warn = []
    fps = f * tsp if framed else None
    if framed and fps < 1 - 1e-9:
        warn.append(f"one sample lasts {tsp:.4g} s per pass < 1 / frame rate ({1 / f:.4g} s): the scan is "
                    f"too fast for the camera; use fewer passes, a longer exposure, a lower oversampling "
                    f"or a higher frame rate (ROI)")
    if continuous and npass == 1:
        warn.append("one-pass mode: the return to OPD min is not counted in the clock time")
    v = st / tsp if continuous else None
    ovh = ins.cube_overheads().to_value(u.s)
    lam_ref = {"Halpha": LAMBDA_HALPHA, "[OIII]5007": LAMBDA_OIII}
    res = {k: r for k, r in resolution_table(ins, lam_ref).items()
           if sim.band[0] <= u.Quantity(lam_ref[k], u.AA).value <= sim.band[1]}
    filt = c["instrument"]["filter"]
    return CubeParams(
        instrument=c["instrument"].get("name", "FTS"), observation_mode=ins.scan_mode.replace("_scan", ""),
        camera_mode=cam, filter=filt if isinstance(filt, str) else str(filt),
        band_nm=(sim.band[0] / 10, sim.band[1] / 10), exposure_h=T / 3600, npass=npass,
        order=int(order), oversampling=float(ins.oversampling), theta_center_deg=theta,
        nyquist_step_nm=st * ins.oversampling, step_nm=st, step_axis_nm=st * corr,
        step_nb=int(n), zpd_index=int(zpd),
        opd_min_nm=-zpd * st, opd_max_nm=(n - 1 - zpd) * st,
        opd_min_axis_nm=-zpd * st * corr, opd_max_axis_nm=(n - 1 - zpd) * st * corr,
        sample_time_s=ts, sample_time_pass_s=tsp, pass_duration_s=T / npass,
        scan_velocity_nm_s=v, scan_velocity_axis_nm_s=None if v is None else v * corr,
        frame_rate_hz=f, frames_per_sample=fps, frames_total=None if f is None else f * T,
        overhead_per_step_s=float(ins.overhead_per_step.to_value(u.s)),
        overhead_per_cube_s=float(ins.overhead_per_cube.to_value(u.s)),
        clock_time_h=(T + ovh) / 3600, resolution=res, warnings=warn)


def get_cube_params(instrument="thesee", R=None, filter=None, exposure_time=None,
                    observation_mode=None, camera_mode=None, npass=None, oversampling=None,
                    frame_rate=None, element_pixels=None, verbose=True, **overrides):
    """Servo parameters of a cube and the matching, ready-to-run Simulation.

    Parameters
    ----------
    instrument : str
        "thesee" or "sitelle": sets every default (INSTRUMENTS).
    R : float
        Resolution λ / FWHM at the reference wavelength of the preset (Hα for THÉSÉE).
    filter : str or [lo, hi] (nm)
        Filter (an ORB filter name such as "SN23", "SN3", or a top-hat band).
    exposure_time : float (hours) or Quantity
        Integration time of the cube on target (overheads excluded).
    observation_mode : "continuous" or "step"
    camera_mode : "pc" (photon counting), "em" (EM amplified) or "ccd"
    npass : int
        Number of passes over the OPD range in one cube (1: forward, 2: forward-backward...).
        It changes the servo velocity, not the SNR (same frames, same samples).
    oversampling : float
        Continuous scan: step = Nyquist step / oversampling.
    frame_rate : float
        Camera frame rate (im/s) in pc / em mode; default: the camera's full-frame maximum
        (16.7 im/s for the HNü 1024). Must be >= FRAME_RATE_MIN. The camera runs at this fixed
        rate whatever the scan speed (frame_policy "fixed").
    element_pixels : int
        Spatial element = element_pixels x element_pixels native pixels (THÉSÉE: 4, i.e. 1.43").
    verbose : bool
        Print the parameters.
    **overrides
        Any Simulation override (airmass=1.1, target="planetary_nebula", oiii=1e-15...).

    Returns
    -------
    Simulation, with the parameters in ``sim.cube_params`` (CubeParams). Change the target with
    ``sim.set(target=..., halpha=...)`` then ``sim.run()`` / ``sim.summary()``, or use
    compare_targets(sim).
    """
    if "exposition_time" in overrides:
        exposure_time = overrides.pop("exposition_time")
    d = instrument_defaults(instrument)
    R = d["R"] if R is None else R
    filter = d["filter"] if filter is None else filter
    exposure_time = d["exposure_time"] if exposure_time is None else exposure_time
    scan = _scan(d["observation_mode"] if observation_mode is None else observation_mode)
    camera_mode = d["camera_mode"] if camera_mode is None else str(camera_mode).lower()
    if npass is None:
        npass = d["npass"] if scan == "continuous" else 1
    npass = int(npass)
    oversampling = d["oversampling"] if oversampling is None else oversampling
    element_pixels = d["element_pixels"] if element_pixels is None else element_pixels

    kw = dict(d["sim"])
    kw["scan"] = scan
    kw["exposure_h"] = _hours(exposure_time)
    kw["detector"] = camera_mode
    if R is not None:
        kw["R"] = float(R)
    if filter is not None:
        kw["filter"] = filter
        if filter != load_config(d["preset"])["instrument"].get("filter"):
            kw["band_nm"] = None          # band of the new filter (where it exceeds 1 % of its max)
    if scan == "continuous" and oversampling is not None:
        kw["scan_oversampling"] = float(oversampling)
    if d["pixel"] is not None:
        pix = (orb_data.config_value(d["preset"], "PIXSCALE", float) if d["pixel"] == "orb"
               else float(d["pixel"]))
        kw["pixel_arcsec"] = pix
        if element_pixels:
            kw["element_arcsec"] = element_pixels * pix
    if camera_mode in ("pc", "em"):
        kw["frame_policy"] = "fixed"
        if frame_rate is not None:
            if float(frame_rate) < FRAME_RATE_MIN - 1e-9:
                raise ValueError(f"frame_rate = {frame_rate} im/s < {FRAME_RATE_MIN} im/s (FRAME_RATE_MIN)")
            kw["detector__fps_max"] = float(frame_rate)
    kw.update(overrides)
    sim = Simulation(d["preset"], **kw)
    if camera_mode in ("pc", "em") and sim.instrument.fps_max < FRAME_RATE_MIN - 1e-9:
        raise ValueError(f"camera frame rate {sim.instrument.fps_max} im/s < {FRAME_RATE_MIN} im/s")
    sim.cube_params = cube_params(sim, npass)
    if verbose:
        print(sim.cube_params.report())
    return sim


def compare_targets(sim, scenarios=None, seed=0):
    """Expected SNR of each line for several kinds of region, with the instrument and cube of
    `sim` (Simulation). scenarios: {label: Simulation overrides}, default DEFAULT_SCENARIOS
    (probe brightnesses). Returns an astropy Table, one row per scenario."""
    scenarios = DEFAULT_SCENARIOS if scenarios is None else scenarios
    rows, lines = [], []
    for label, ov in scenarios.items():
        s = Simulation(sim.config, seed=seed, **ov)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            s.run()
        r = dict(scenario=label)
        for k, v in s.snr.items():
            r[k] = round(v, 1)
            if k not in lines:
                lines.append(k)
        r["warnings"] = len(s.results["warnings"])
        rows.append(r)
    tab = Table(rows=[{**{k: np.nan for k in lines}, **r} for r in rows],
                names=["scenario"] + lines + ["warnings"])
    tab.meta["simulation"] = repr(sim)
    return tab


# ======================================================================
# Dates
# ======================================================================

def _year(y):
    y = int(y)
    return 2000 + y if y < 100 else y


def _one(s):
    """(first night, last night) of one date token."""
    if isinstance(s, _dt.datetime):
        return s.date(), s.date()
    if isinstance(s, _dt.date):
        return s, s
    if isinstance(s, Time):
        d = s.to_datetime().date()
        return d, d
    s = str(s).strip()
    m = re.fullmatch(r"(\d{2}|\d{4})[/\-.](\d{1,2})[/\-.](\d{1,2})", s)
    if m:
        d = _dt.date(_year(m[1]), int(m[2]), int(m[3]))
        return d, d
    m = re.fullmatch(r"(\d{2}|\d{4})[/\-.](\d{1,2})", s)
    if m:
        y, mo = _year(m[1]), int(m[2])
        last = (_dt.date(y + (mo == 12), mo % 12 + 1, 1) - _dt.timedelta(days=1))
        return _dt.date(y, mo, 1), last
    m = re.fullmatch(r"(\d{2}|\d{4})", s)
    if m:
        y = _year(m[1])
        return _dt.date(y, 1, 1), _dt.date(y, 12, 31)
    raise ValueError(f"date {s!r}: expected YY/MM/DD, YYYY-MM-DD, YY/MM, YYYY or a range")


def parse_dates(date):
    """(first night, last night) as datetime.date. A night is named by the date of its evening.

    "26/11/30" -> one night; "26/11" -> November 2026; "2026" -> the year;
    ("26/11/01", "26/12/15") or "26/11/01..26/12/15" -> inclusive range."""
    if isinstance(date, (tuple, list)) and len(date) == 2:
        a, b = _one(date[0])[0], _one(date[1])[1]
    else:
        s = date if not isinstance(date, str) else date.strip()
        parts = re.split(r"\s*\.\.\s*|\s+to\s+|\s+-\s+|\s*→\s*", s) if isinstance(s, str) else [s]
        if len(parts) == 2:
            a, b = _one(parts[0])[0], _one(parts[1])[1]
        else:
            a, b = _one(s)
    if b < a:
        raise ValueError(f"empty date range {a} .. {b}")
    return a, b


# ======================================================================
# Target resolution
# ======================================================================

_CFA_SESAME = "https://vizier.cfa.harvard.edu/viz-bin/nph-sesame/"


_RESOLVED = {}


def resolve_target(target):
    """(name, SkyCoord): the local catalogues first (ephemeris.KNOWN_TARGETS, the packaged
    target catalogue), then Sesame (CfA mirror first, 30 s timeout)."""
    if isinstance(target, str) and _key(target) in _RESOLVED:
        return target, _RESOLVED[_key(target)]
    if isinstance(target, str):
        cat = load_target_catalog(missing_ok=True)
        if cat is not None:
            k = _key(target)
            for col in ("name", "id", "aliases"):
                hit = (np.flatnonzero(cat[f"_{col}_key"] == k) if col != "aliases" else
                       np.flatnonzero([k in a for a in cat["_aliases_key"]]))
                if hit.size:
                    r = cat[hit[0]]
                    return target, SkyCoord(float(r["ra"]) * u.deg, float(r["dec"]) * u.deg)
    try:
        from astropy.coordinates import name_resolve
        from astropy.utils.data import conf
        urls = [_CFA_SESAME] + [x for x in name_resolve.sesame_url.get() if "cfa" not in x]
        with name_resolve.sesame_url.set(urls), conf.set_temp("remote_timeout", 30):
            name, c = _eph.resolve(target)
        if isinstance(target, str):
            _RESOLVED[_key(target)] = c
        return name, c
    except ImportError:          # pragma: no cover
        return _eph.resolve(target)


def _resolve_many(targets):
    if isinstance(targets, (str, SkyCoord)) or (isinstance(targets, tuple) and len(targets) == 2
                                                and isinstance(targets[0], str)
                                                and _eph._looks_like_coord(targets[1])):
        targets = [targets]
    if isinstance(targets, dict):
        targets = list(targets.items())
    return [resolve_target(t) for t in targets]


# ======================================================================
# Night grid (vectorised over targets)
# ======================================================================

def _night_grid(site, first, last, step_min=5.0, sun_alt=-18.0):
    """Astronomical-night samples between the evening of `first` and the morning after `last`."""
    t0 = _eph._local_noon_mjd(first, site)
    t1 = _eph._local_noon_mjd(last, site) + 1.0
    mjd = np.arange(t0, t1, step_min / 1440.0)
    g = _eph._sun_moon_lst(mjd, site.location, coarse_h=0.5, moon_h=1.0)
    lat = np.radians(site.lat_deg)
    sun = _eph._alt(lat, g["lst"], g["sun_ra"], g["sun_dec"])
    dark = sun < np.radians(sun_alt)
    off = site.lon_deg / 360.0
    night = np.floor(mjd + off - 0.5).astype(int)
    moon_alt = _eph._alt(lat, g["lst"], g["moon_ra"], g["moon_dec"])
    elong = _eph._sep(g["sun_ra"], g["sun_dec"], g["moon_ra"], g["moon_dec"])
    nights = np.arange(_eph._date_mjd(first), _eph._date_mjd(last) + 1)
    return dict(mjd=mjd[dark], lst=g["lst"][dark], night=night[dark], nights=nights,
                moon_ra=g["moon_ra"][dark], moon_dec=g["moon_dec"][dark],
                moon_alt=np.degrees(moon_alt[dark]), moon_illum=(1 - np.cos(elong[dark])) / 2,
                lat=lat, step_h=step_min / 60.0)


def _apparent_many(coords, mjd):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        t = coords.icrs.transform_to(TETE(obstime=Time(mjd, format="mjd")))
    return t.ra.rad, t.dec.rad


def _airmass(alt):
    with np.errstate(divide="ignore"):
        return np.where(alt > 0, 1.0 / np.sin(alt), np.inf)


def _nightly_stats(grid, coords, max_airmass, chunk=256):
    """Per target and per night (arrays of shape (n_targets, n_nights)), during the
    astronomical night: xmin (best airmass), tmin (mjd of the best airmass), hours with
    X <= max_airmass, xmean (mean airmass of those samples), t_start / t_end (mjd of the first
    and last of those samples)."""
    ra, dec = _apparent_many(coords, float(np.mean(grid["mjd"])) if grid["mjd"].size else 0.0)
    ra, dec = np.atleast_1d(ra), np.atleast_1d(dec)
    shape = (ra.size, grid["nights"].size)
    out = dict(xmin=np.full(shape, np.inf), tmin=np.full(shape, np.nan), hours=np.zeros(shape),
               xmean=np.full(shape, np.nan), t_start=np.full(shape, np.nan), t_end=np.full(shape, np.nan))
    if grid["mjd"].size == 0:
        return out
    col = np.searchsorted(grid["nights"], grid["night"])
    starts = np.flatnonzero(np.r_[True, np.diff(col) != 0])
    ends = np.r_[starts[1:], col.size]
    cols = col[starts]
    mjd = grid["mjd"]
    for i in range(0, ra.size, chunk):
        sl = slice(i, i + chunk)
        X = _airmass(_eph._alt(grid["lat"], grid["lst"][None, :], ra[sl, None], dec[sl, None]))
        out["xmin"][sl, cols] = np.minimum.reduceat(X, starts, axis=1)
        am = np.array([np.argmin(X[:, a:b], axis=1) + a for a, b in zip(starts, ends)]).T
        out["tmin"][sl, cols] = mjd[am]
        ok = X <= max_airmass
        n = np.add.reduceat(ok.astype(float), starts, axis=1)
        out["hours"][sl, cols] = n * grid["step_h"]
        with np.errstate(invalid="ignore", divide="ignore"):
            out["xmean"][sl, cols] = np.add.reduceat(np.where(ok, X, 0.0), starts, axis=1) / n
        t0 = np.minimum.reduceat(np.where(ok, mjd[None, :], np.inf), starts, axis=1)
        t1 = np.maximum.reduceat(np.where(ok, mjd[None, :], -np.inf), starts, axis=1)
        out["t_start"][sl, cols] = np.where(np.isfinite(t0), t0, np.nan)
        out["t_end"][sl, cols] = np.where(np.isfinite(t1), t1, np.nan)
    return out


def _local_time_str(mjd, site):
    if not np.isfinite(mjd):
        return "—"
    dt = Time(mjd + site.tz_hours / 24, format="mjd").to_datetime()
    return dt.strftime("%H:%M")


# ======================================================================
# 2. Target ephemeris
# ======================================================================

class TargetEphemeris:
    """Result of get_target_ephemeris: `table` (astropy Table) and `plot()`.

    One night: one row per time sample (local time, altitude, airmass, Sun and Moon).
    Several nights: one row per night and per target (best airmass, its local time, hours
    with airmass <= max_airmass during the astronomical night, Moon illumination)."""

    def __init__(self, kind, site, first, last, targets, table, max_airmass, data=None):
        self.kind, self.site, self.first, self.last = kind, site, first, last
        self.targets, self.table, self.max_airmass, self.data = targets, table, max_airmass, data

    def __repr__(self):
        return f"TargetEphemeris({self.site.name}, {self.first}..{self.last}, " \
               f"{', '.join(n for n, _ in self.targets)})\n" + self.summary()

    def summary(self):
        out = []
        if self.kind == "night":
            for name, _ in self.targets:
                X = self.table[f"airmass {name}"]
                dark = self.table["sun_alt"] < -18
                ok = dark & (X <= self.max_airmass)
                i = int(np.argmin(np.where(dark, X, np.inf)))
                out.append(f"{name}: best airmass {X[i]:.3f} at {self.table['local_time'][i]} "
                           f"(astronomical night); {ok.sum() * self.data['step_h']:.1f} h with "
                           f"X <= {self.max_airmass:g}")
        else:
            for name, _ in self.targets:
                t = self.table[self.table["target"] == name]
                good = np.isfinite(t["airmass_min"])
                if good.any():
                    i = int(np.argmin(np.where(good, t["airmass_min"], np.inf)))
                    out.append(f"{name}: best airmass {t['airmass_min'][i]:.3f} on the night of "
                               f"{t['night'][i]} at {t['time_min'][i]}; {t['hours'].sum():.0f} h with "
                               f"X <= {self.max_airmass:g} over {len(t)} nights")
                else:
                    out.append(f"{name}: never in astronomical night")
        return "\n".join(out)

    def plot(self, ax=None, ylim=(1.0, 2.5)):
        import matplotlib.pyplot as plt
        if self.kind == "night":
            names = [n for n, _ in self.targets]
            coords = {n: c for n, c in self.targets}
            return _eph.plot_airmass_night([(n, coords[n]) for n in names], self.first, site=self.site,
                                           max_airmass=self.max_airmass, ax=ax, ylim=ylim)
        import matplotlib.dates as mdates
        if ax is None:
            _, (ax, ax2) = plt.subplots(2, 1, figsize=(10, 6.5), sharex=True,
                                        gridspec_kw=dict(height_ratios=[3, 2]))
        else:
            ax2 = None
        t0 = self.table[self.table["target"] == self.targets[0][0]]
        dates = np.array([_dt.date.fromisoformat(d) for d in t0["night"]])
        ax.fill_between(dates, t0["h_night_start"], t0["h_night_end"], color="midnightblue", alpha=0.12,
                        step="mid", lw=0, label="astronomical night")
        for i, (name, _) in enumerate(self.targets):
            t = self.table[self.table["target"] == name]
            col = f"C{i % 10}"
            ax.fill_between(dates, t["h_start"], t["h_end"], color=col, alpha=0.35, step="mid", lw=0,
                            label=f"{name}: X ≤ {self.max_airmass:g}")
            hmin = np.array([(_hm(tm) if tm != "—" else np.nan) for tm in t["time_min"]])
            hmin[1:][np.abs(np.diff(hmin)) > 2] = np.nan      # do not join across a wrap
            ax.plot(dates, hmin, color=col, lw=1, ls=":", drawstyle="steps-mid")
            if ax2 is not None:
                ax2.plot(dates, t["airmass_mean"], color=col, lw=1.6, drawstyle="steps-mid",
                         label=f"{name} (mean over X ≤ {self.max_airmass:g})")
                ax2.plot(dates, t["airmass_min"], color=col, lw=0.8, ls=":", drawstyle="steps-mid")
        ax.invert_yaxis()
        ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v % 24:02.0f}h"))
        tz = self.site.utc_offset_h
        ax.set_ylabel("local time" + (f" (UTC{tz:+g})" if tz is not None else ""))
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8, loc="upper right")
        ax.set_title(f"{self.site.name}, nights {self.first} to {self.last}: windows with X ≤ "
                     f"{self.max_airmass:g} in astronomical night (dotted: time of the best airmass)",
                     fontsize=10)
        if ax2 is not None:
            ax2.set_ylim(ylim[0], self.max_airmass + 0.05)
            ax2.invert_yaxis()
            ax2.set_ylabel("airmass")
            ax2.grid(alpha=0.3)
            ax2.legend(fontsize=8, loc="lower right")
            ax2.set_title("solid: mean airmass of the window; dotted: best airmass of the night", fontsize=9)
            loc = mdates.AutoDateLocator()
            ax2.xaxis.set_major_locator(loc)
            ax2.xaxis.set_major_formatter(mdates.ConciseDateFormatter(loc))
        return ax


def _hm(s):
    """'HH:MM' -> hours from local midnight in (-12, 12]."""
    h, m = (int(x) for x in s.split(":"))
    v = h + m / 60
    return v - 24 if v > 12 else v


def get_target_ephemeris(site="omm", date=None, target="NGC 7635", max_airmass=1.5, plot=True,
                         step_min=None, sun_alt=-18.0):
    """Airmass of one or several targets for a night or a range of nights.

    site : Site or name ("omm", "thesee", "maunakea", "sitelle", "paranal", astropy site name).
    date : "YY/MM/DD" (one night: airmass curve vs local time), "YY/MM" (a month), "YYYY"
           (a year) or a range (start, end) / "start..end": best airmass and observable hours
           per night. Default: tonight.
    target : name, (name, coordinates), SkyCoord, or a list of them.
    max_airmass : limit for the observable hours.
    plot : draw the figure (TargetEphemeris.plot()).
    """
    site = get_site(site)
    first, last = parse_dates(_dt.date.today() if date is None else date)
    targets = _resolve_many(target)
    if first == last:
        step = 2.0 if step_min is None else step_min
        tr = _eph.airmass_night(targets, first, site=site, step=step * u.min)
        tab = Table()
        tab["local_time"] = [_local_time_str(m, site) for m in tr["mjd"]]
        tab["hour"] = np.round(tr["hour"], 3)
        tab["utc"] = Time(tr["mjd"], format="mjd").isot
        tab["sun_alt"] = np.round(tr["sun_alt"], 2)
        tab["moon_alt"] = np.round(tr["moon_alt"], 2)
        for name, alt in tr["targets"].items():
            tab[f"alt {name}"] = np.round(alt, 2)
            tab[f"airmass {name}"] = np.round(tr["airmass"][name], 4)
        tab.meta.update(site=site.name, night=str(first), moon_illumination=tr["moon_illumination"],
                        max_airmass=max_airmass)
        res = TargetEphemeris("night", site, first, last, targets, tab, max_airmass,
                              data=dict(step_h=step / 60))
    else:
        step = 5.0 if step_min is None else step_min
        grid = _night_grid(site, first, last, step, sun_alt)
        coords = SkyCoord([c.ra for _, c in targets], [c.dec for _, c in targets])
        st = _nightly_stats(grid, coords, max_airmass)
        col = np.searchsorted(grid["nights"], grid["night"])
        nn = grid["nights"].size
        cnt = np.bincount(col, minlength=nn)
        s = np.bincount(col, weights=grid["moon_illum"], minlength=nn)
        illum = np.where(cnt > 0, s / np.maximum(cnt, 1), np.nan)
        dark_h = cnt * grid["step_h"]
        night_start = np.full(nn, np.nan)
        night_end = np.full(nn, np.nan)
        np.fmin.at(night_start, col, grid["mjd"])
        np.fmax.at(night_end, col, grid["mjd"])

        def hloc(m, n):          # hours from local midnight (negative before)
            return (m - n - 1) * 24 + site.tz_hours

        rows = []
        f = lambda x, nd=4: round(float(x), nd) if np.isfinite(x) else np.nan   # noqa: E731
        for i, (name, _) in enumerate(targets):
            for j, n in enumerate(grid["nights"]):
                rows.append(dict(
                    target=name, night=str(Time(n, format="mjd").to_datetime().date()),
                    airmass_min=f(st["xmin"][i, j]), time_min=_local_time_str(st["tmin"][i, j], site),
                    hours=round(float(st["hours"][i, j]), 2), airmass_mean=f(st["xmean"][i, j]),
                    start=_local_time_str(st["t_start"][i, j], site),
                    end=_local_time_str(st["t_end"][i, j], site),
                    dark_hours=round(float(dark_h[j]), 2), moon_illumination=f(illum[j], 2),
                    h_start=f(hloc(st["t_start"][i, j], n), 3), h_end=f(hloc(st["t_end"][i, j], n), 3),
                    h_night_start=f(hloc(night_start[j], n), 3), h_night_end=f(hloc(night_end[j], n), 3)))
        tab = Table(rows=rows)
        tab.meta.update(site=site.name, first=str(first), last=str(last), max_airmass=max_airmass,
                        sun_alt=sun_alt,
                        columns="airmass_min: best airmass in astronomical night (time_min, local); "
                                "hours, airmass_mean, start, end: samples with airmass <= max_airmass; "
                                "h_*: hours from local midnight")
        res = TargetEphemeris("range", site, first, last, targets, tab, max_airmass)
    if plot:
        res.plot()
    return res


# ======================================================================
# 3. Target lists
# ======================================================================

_CATALOG = None


def load_target_catalog(path=None, missing_ok=False):
    """The packaged target catalogue (astropy Table), cached in memory."""
    global _CATALOG
    p = Path(path) if path else CATALOG_PATH
    if _CATALOG is not None and path is None:
        return _CATALOG
    if not p.exists():
        if missing_ok:
            return None
        raise FileNotFoundError(f"target catalogue {p} not found: run etc.tools.build_target_catalog()")
    cat = Table.read(p, format="ascii.ecsv")
    cat["_name_key"] = [_key(x) for x in cat["name"]]
    cat["_id_key"] = [_key(x) for x in cat["id"]]
    al = np.ma.filled(cat["aliases"], "") if "aliases" in cat.colnames else [""] * len(cat)
    cat["_aliases_key"] = [{_key(a) for a in str(x).split(";") if a.strip()} for x in al]
    if path is None:
        _CATALOG = cat
    return cat


def rayleigh_to_sb(R, lam_AA=6562.8):
    """Surface brightness (erg/s/cm²/arcsec²) of R rayleighs at λ."""
    return _rayleigh_to_sb(np.asarray(R, float), lam_AA)


def get_targets_list(site="omm", date=None, max_airmass=1.5, min_size=1.0, types=None,
                     min_hours=0.0, dec_range=None, sun_alt=-18.0, step_min=5.0, sort="hours",
                     catalog=None):
    """Extended targets that are observable from `site` during `date` (see parse_dates).

    A target is kept when, during the astronomical night, its airmass goes below max_airmass
    (default 1.5) for at least min_hours, and its size is >= min_size arcmin (default 1').

    Columns: name, id, type (HII, PN, SNR, GAL), coordinates, size (arcmin), best airmass
    reached over the period (and the night and local time), hours with X <= max_airmass
    (sum over the period, and the best night), brightness:
      - ha_sb_p10 / ha_sb_p50 / ha_sb_p90: Hα surface brightness (erg/s/cm²/arcsec²), 10, 50
        and 90th percentiles inside the object on the Finkbeiner (2003) Hα map (6' resolution:
        compact or small objects are diluted; foreground included); ha_sb_bg: local background;
      - hb_sb: mean Hβ surface brightness of PNe (Cahn et al. 1992 flux / area, not dereddened);
      - sh2_class: Sharpless brightness class (1 faint to 3 bright); radio_Jy: SNR 1 GHz flux
        (Green); gal_sb_B: RC3 mean B surface brightness (mag/arcsec²) of galaxies.
    types: subset of ("HII", "PN", "SNR", "GAL"); default all.
    """
    site = get_site(site)
    first, last = parse_dates(_dt.date.today() if date is None else date)
    cat = load_target_catalog() if catalog is None else catalog
    keep = np.asarray(cat["size_arcmin"], float) >= min_size
    if types is not None:
        types = [types] if isinstance(types, str) else list(types)
        keep &= np.isin(cat["type"], [t.upper() for t in types])
    # quick cut: a target never higher than the airmass limit at transit
    alt_max = 90 - np.abs(site.lat_deg - np.asarray(cat["dec"], float))
    keep &= alt_max >= np.degrees(np.arcsin(1 / max_airmass)) - 0.5
    if dec_range is not None:
        keep &= (np.asarray(cat["dec"], float) >= dec_range[0]) & (np.asarray(cat["dec"], float) <= dec_range[1])
    sub = cat[keep]
    grid = _night_grid(site, first, last, step_min, sun_alt)
    coords = SkyCoord(np.asarray(sub["ra"], float) * u.deg, np.asarray(sub["dec"], float) * u.deg)
    st = _nightly_stats(grid, coords, max_airmass)
    xmin, tmin, hours = st["xmin"], st["tmin"], st["hours"]
    best = np.argmin(xmin, axis=1)
    idx = np.arange(len(sub))
    out = Table()
    for c in ("name", "aliases", "id", "type"):
        if c in sub.colnames:
            out[c] = np.ma.filled(sub[c], "") if c == "aliases" else sub[c]
    out["ra"] = coords.ra.to_string(u.hourangle, sep=":", precision=0)
    out["dec"] = coords.dec.to_string(u.deg, sep=":", precision=0, alwayssign=True)
    out["size_arcmin"] = sub["size_arcmin"]
    out["airmass_min"] = np.round(xmin[idx, best], 3)
    out["night_best"] = [str(Time(grid["nights"][b], format="mjd").to_datetime().date()) for b in best]
    out["time_best"] = [_local_time_str(m, site) for m in tmin[idx, best]]
    out["hours"] = np.round(hours.sum(axis=1), 2)
    with np.errstate(invalid="ignore"):
        xm = np.nansum(np.nan_to_num(st["xmean"]) * hours, axis=1) / hours.sum(axis=1)
    out["airmass_mean"] = np.round(xm, 3)
    out["hours_best_night"] = np.round(hours.max(axis=1), 2)
    for k in ("p10", "p50", "p90", "bg"):
        out[f"ha_sb_{k}"] = rayleigh_to_sb(np.asarray(sub[f"ha_{k}_R"], float))
        out[f"ha_sb_{k}"].format = ".2e"
    out["hb_sb"] = sub["hb_sb"]
    out["hb_sb"].format = ".2e"
    for c in ("sh2_class", "radio_Jy", "gal_sb_B"):
        out[c] = sub[c]
    ok = (out["airmass_min"] <= max_airmass) & (out["hours"] >= max(min_hours, 1e-9))
    out = out[ok]
    if sort == "hours":
        out.sort(["hours", "size_arcmin"], reverse=True)
    elif sort:
        out.sort(sort)
    out.meta.update(site=site.name, first=str(first), last=str(last), max_airmass=max_airmass,
                    min_size_arcmin=min_size, sun_alt=sun_alt,
                    note="ha_sb_* in erg/s/cm2/arcsec2 from the Finkbeiner (2003) Halpha map (6' beam)")
    return out


# ======================================================================
# Catalogue construction (network, run once)
# ======================================================================

VIZIER_MIRRORS = ("vizier.cds.unistra.fr", "vizier.idia.ac.za", "vizier.cfa.harvard.edu",
                  "vizier.nao.ac.jp")
SKYVIEW_URL = "https://skyview.gsfc.nasa.gov/current/cgi/runquery.pl"


def _vizier(source, columns, mirrors=VIZIER_MIRRORS, timeout=180):
    import requests
    err = None
    for host in mirrors:
        try:
            r = requests.get(f"https://{host}/viz-bin/votable",
                             params={"-source": source, "-out": ",".join(columns),
                                     "-out.max": "unlimited"}, timeout=timeout)
            if r.ok and b"<TABLE" in r.content:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    return Table.read(io.BytesIO(r.content), format="votable")
            err = f"{host}: HTTP {r.status_code}"
        except Exception as e:   # network errors: try the next mirror
            err = f"{host}: {e}"
    raise RuntimeError(f"VizieR query {source} failed on every mirror ({err})")


def _halpha_stats(ra, dec, size_arcmin, timeout=120):
    """(p10, p50, p90, background) in rayleighs of the Finkbeiner Hα map inside a disc of
    diameter size_arcmin (at least the 6' map resolution) and in the annulus up to 2 x size."""
    import requests
    from astropy.io import fits
    r_in = max(size_arcmin / 2, 3.0)
    fov = min(max(4 * r_in, 24.0), 360.0) / 60.0       # deg
    npix = 64
    g = SkyCoord(ra * u.deg, dec * u.deg).galactic
    r = requests.get(SKYVIEW_URL, params={"Position": f"{g.l.deg:.5f},{g.b.deg:.5f}",
                                          "Coordinates": "Galactic", "Survey": "H-Alpha Comp",
                                          "Pixels": npix, "Size": f"{fov:.4f}", "Return": "FITS"},
                     timeout=timeout)
    r.raise_for_status()
    d = fits.open(io.BytesIO(r.content))[0].data
    if d is None or d.ndim != 2:          # SkyView returns a 1-pixel file where it has no data
        return (np.nan,) * 4
    d = d.astype(float)
    y, x = np.indices(d.shape)
    rr = np.hypot(x - (npix - 1) / 2, y - (npix - 1) / 2) * fov * 60 / npix
    inside = (rr <= r_in) & np.isfinite(d)
    ring = (rr > r_in) & (rr <= 2 * r_in) & np.isfinite(d)
    p = np.percentile(d[inside], [10, 50, 90]) if inside.any() else [np.nan] * 3
    bg = float(np.median(d[ring])) if ring.any() else np.nan
    return float(p[0]), float(p[1]), float(p[2]), bg


def _sexa(ra, dec):
    return SkyCoord(ra, dec, unit=(u.hourangle, u.deg))


def build_target_catalog(path=None, dec_min=-40.0, min_size=1.0, halpha=True, workers=4,
                         mirrors=VIZIER_MIRRORS, verbose=True):
    """Build etc/data/catalogs/targets.ecsv (network: VizieR and SkyView; ~10 min).

    Sources (VizieR):
      HII  Sharpless (1959) VII/20: diameter, brightness class 1-3; positions from the
           galactic coordinates of the catalogue.
      PN   Acker et al. (1992) Strasbourg-ESO catalogue V/84 (optical diameters) and Cahn,
           Kaler & Stanghellini (1992) J/A+AS/94/399 (Hβ flux, angular radius): mean Hβ
           surface brightness.
      SNR  Green (2019) VII/297: size, 1 GHz flux.
      GAL  RC3 (de Vaucouleurs et al. 1991) VII/155: D25, mean B surface brightness m'e.
    Hα brightness of HII, PN and SNR: Finkbeiner (2003) all-sky Hα map (SkyView "H-Alpha Comp",
    rayleighs, 6' resolution).
    """
    def say(*a):
        if verbose:
            print(*a, flush=True)

    rows = []
    # HII: Sharpless
    t = _vizier("VII/20", ["Sh2", "GLon", "GLat", "Diam", "Bright"], mirrors)
    g = SkyCoord(np.asarray(t["GLon"], float) * u.deg, np.asarray(t["GLat"], float) * u.deg,
                 frame="galactic").icrs
    for r, c in zip(t, g):
        rows.append(dict(name=f"Sh2-{int(r['Sh2'])}", id=f"Sh2-{int(r['Sh2'])}", type="HII",
                         ra=c.ra.deg, dec=c.dec.deg, size_arcmin=float(r["Diam"]),
                         size_min_arcmin=float(r["Diam"]), sh2_class=int(r["Bright"])))
    say(f"Sharpless: {len(t)}")
    # PN: Acker + CKS
    m = _vizier("V/84/main", ["PNG", "Name", "_RA.icrs", "_DE.icrs"], mirrors)
    dm = _vizier("V/84/diam", ["PNG", "oDiam"], mirrors)
    diam = {str(a).strip(): float(b) for a, b in zip(dm["PNG"], dm["oDiam"]) if np.isfinite(b)}
    cks = _vizier("J/A+AS/94/399/table1", ["Name", "log(FHb)", "_RA", "_DE"], mirrors)
    rad = _vizier("J/A+AS/94/399/table4", ["Name", "RadAng"], mirrors)
    radd = {str(a).strip(): float(b) for a, b in zip(rad["Name"], rad["RadAng"]) if np.isfinite(b)}
    ck = SkyCoord(np.asarray(cks["_RA"], float) * u.deg, np.asarray(cks["_DE"], float) * u.deg)
    pc = _sexa(m["_RA.icrs"], m["_DE.icrs"])
    idx, sep, _ = pc.match_to_catalog_sky(ck)
    n_pn = 0
    for k, (r, c) in enumerate(zip(m, pc)):
        png = str(r["PNG"]).strip()
        d_as = diam.get(png, np.nan)
        hb = np.nan
        if sep[k] < 60 * u.arcsec:
            cr = cks[idx[k]]
            ra_as = radd.get(str(cr["Name"]).strip(), np.nan)
            if np.isfinite(cr["log_FHb_"]) and np.isfinite(ra_as) and ra_as > 0:
                hb = 10 ** float(cr["log_FHb_"]) / (np.pi * ra_as**2)
                if not np.isfinite(d_as) or d_as <= 0:
                    d_as = 2 * ra_as
        if not np.isfinite(d_as):
            continue
        n_pn += 1
        rows.append(dict(name=" ".join(str(r["Name"]).split()), id=f"PNG {png}", type="PN",
                         ra=c.ra.deg, dec=c.dec.deg, size_arcmin=d_as / 60, size_min_arcmin=d_as / 60,
                         hb_sb=hb))
    say(f"PN: {n_pn}")
    # SNR: Green
    t = _vizier("VII/297", ["SNR", "RAJ2000", "DEJ2000", "MajDiam", "MinDiam", "S(1GHz)", "Names"], mirrors)
    c = _sexa(t["RAJ2000"], t["DEJ2000"])
    for r, cc in zip(t, c):
        names = str(r["Names"]).strip()
        maj = float(r["MajDiam"])
        mn = float(r["MinDiam"]) if np.isfinite(r["MinDiam"]) else maj
        rows.append(dict(name=names if names and names != "--" else f"SNR G{str(r['SNR'])[1:]}",
                         id=f"SNR {r['SNR']}", type="SNR", ra=cc.ra.deg, dec=cc.dec.deg,
                         size_arcmin=maj, size_min_arcmin=mn,
                         radio_Jy=float(r["S_1GHz_"]) if np.isfinite(r["S_1GHz_"]) else np.nan))
    say(f"SNR: {len(t)}")
    # Galaxies: RC3, D25 >= min_size
    t = _vizier("VII/155", ["RA2000", "DE2000", "name", "altname", "PGC", "D25", "R25", "m'e"], mirrors)
    d25 = 0.1 * 10 ** np.asarray(t["D25"], float)
    ok = np.isfinite(d25) & (d25 >= min_size)
    t, d25 = t[ok], d25[ok]
    c = _sexa(t["RA2000"], t["DE2000"])
    r25 = np.asarray(t["R25"], float)
    me = np.asarray(t["m_e"] if "m_e" in t.colnames else t["m'e"], float) + 2.5 * np.log10(3600)
    for k, (r, cc) in enumerate(zip(t, c)):
        nm = " ".join(str(r["name"]).split())
        alt = " ".join(str(r["altname"]).split())
        if (not nm or nm.startswith("A ")) and alt:    # anonymous RC3 designation: use UGC/MCG
            nm = alt
        pgc = " ".join(str(r["PGC"]).split())
        rows.append(dict(name=nm or pgc, id=pgc, type="GAL", ra=cc.ra.deg, dec=cc.dec.deg,
                         size_arcmin=d25[k],
                         size_min_arcmin=d25[k] / 10 ** r25[k] if np.isfinite(r25[k]) else d25[k],
                         gal_sb_B=me[k]))
    say(f"galaxies (D25 >= {min_size}'): {len(t)}")

    cols = ["name", "id", "type", "aliases", "ra", "dec", "size_arcmin", "size_min_arcmin", "sh2_class",
            "hb_sb", "radio_Jy", "gal_sb_B", "ha_p10_R", "ha_p50_R", "ha_p90_R", "ha_bg_R"]
    defaults = dict(aliases="", sh2_class=0, hb_sb=np.nan, radio_Jy=np.nan, gal_sb_B=np.nan,
                    ha_p10_R=np.nan, ha_p50_R=np.nan, ha_p90_R=np.nan, ha_bg_R=np.nan)
    rows = [{**defaults, **r} for r in rows if r["dec"] >= dec_min and r["size_arcmin"] >= min_size]
    tab = Table(rows=rows, names=cols, dtype=[str, str, str, "U400"] + [float] * 4 + [int] + [float] * 7)
    tab.sort(["type", "ra"])
    tab.meta.update(dec_min=dec_min, min_size_arcmin=min_size)
    return _finish_catalog(tab, path, halpha=halpha, aliases=True, workers=workers, say=say)


def update_target_catalog(path=None, halpha=True, aliases=True, workers=4, verbose=True):
    """Complete the catalogue: Hα statistics still missing (SkyView failures) and the aliases
    of the HII regions (NGC/IC cross-match)."""
    def say(*a):
        if verbose:
            print(*a, flush=True)
    p = Path(path) if path else CATALOG_PATH
    tab = Table.read(p, format="ascii.ecsv")
    if "aliases" not in tab.colnames:
        tab.add_column(np.array([""] * len(tab), dtype="U400"), name="aliases", index=3)
    else:
        tab["aliases"] = np.array([str(x) if x is not np.ma.masked else "" for x in
                                   np.ma.filled(tab["aliases"], "")], dtype="U400")
    return _finish_catalog(tab, path, halpha=halpha, aliases=aliases, workers=workers, say=say)


def _ngc_aliases(tab, mirrors=VIZIER_MIRRORS):
    """Aliases of the HII regions from the NGC/IC (Sinnott 1988, VizieR VII/118): NGC/IC
    nebulae (types Nb, C+N) inside the Sharpless region (radius max(D/2, 3')), with their
    common names (VII/118/names, e.g. "Bubble nebula", "M 42")."""
    ngc = _vizier("VII/118/ngc2000", ["Name", "Type", "RAB2000", "DEB2000"], mirrors)
    ngc = ngc[np.isin([str(t).strip() for t in ngc["Type"]], ["Nb", "C+N"])]
    names = _vizier("VII/118/names", ["Object", "Name"], mirrors)
    common = {}
    for obj, nm in zip(names["Object"], names["Name"]):
        common.setdefault(str(nm).strip(), []).append(" ".join(str(obj).split()))

    def label(n):
        n = str(n).strip()
        return f"IC {n[1:]}" if n.startswith("I") else f"NGC {n}"
    nc = _sexa(ngc["RAB2000"], ngc["DEB2000"])
    hii = np.flatnonzero(tab["type"] == "HII")
    hc = SkyCoord(np.asarray(tab["ra"], float)[hii] * u.deg, np.asarray(tab["dec"], float)[hii] * u.deg)
    out = {}
    for k, c in zip(hii, hc):
        r = max(float(tab["size_arcmin"][k]) / 2, 3.0)
        sep = c.separation(nc).arcmin
        al = []
        for j in np.argsort(sep):
            if sep[j] > r:
                break
            al.append(label(ngc["Name"][j]))
            al += common.get(str(ngc["Name"][j]).strip(), [])
        out[k] = "; ".join(dict.fromkeys(al))
    return out


def _finish_catalog(tab, path, halpha=True, aliases=True, workers=4, say=print):
    def run(todo, fn, label):
        say(f"{label} for {todo.size} objects...")
        done = 0
        with concurrent.futures.ThreadPoolExecutor(workers) as ex:
            for i, res in ex.map(fn, todo):
                yield i, res
                done += 1
                if done % 100 == 0:
                    say(f"  {done}/{todo.size}")

    if halpha:
        todo = np.flatnonzero(np.isin(tab["type"], ["HII", "PN", "SNR"])
                              & ~np.isfinite(np.asarray(tab["ha_p50_R"], float)))

        def job(i):
            for attempt in range(4):
                try:
                    return i, _halpha_stats(float(tab["ra"][i]), float(tab["dec"][i]),
                                            float(tab["size_arcmin"][i]))
                except Exception:
                    import time
                    time.sleep(2 + 3 * attempt)
            return i, (np.nan,) * 4
        for i, (p10, p50, p90, bg) in run(todo, job, "Hα map statistics (SkyView)"):
            tab["ha_p10_R"][i], tab["ha_p50_R"][i], tab["ha_p90_R"][i], tab["ha_bg_R"][i] = p10, p50, p90, bg
        say(f"  missing: {int(np.sum(~np.isfinite(np.asarray(tab['ha_p50_R'], float)[todo])))}")
    if aliases:
        say("aliases of the HII regions (NGC/IC)...")
        for k, al in _ngc_aliases(tab).items():
            tab["aliases"][k] = al
    for c in ("ra", "dec"):
        tab[c] = np.round(np.asarray(tab[c], float), 5)
    for c in ("size_arcmin", "size_min_arcmin", "gal_sb_B", "radio_Jy", "ha_p10_R", "ha_p50_R",
              "ha_p90_R", "ha_bg_R"):
        tab[c] = np.round(np.asarray(tab[c], float), 3)
    tab["ra"].unit = tab["dec"].unit = u.deg
    tab["size_arcmin"].unit = tab["size_min_arcmin"].unit = u.arcmin
    tab["hb_sb"].unit = u.erg / u.s / u.cm**2 / u.arcsec**2
    tab["gal_sb_B"].unit = u.mag / u.arcsec**2
    tab["radio_Jy"].unit = u.Jy
    for c in ("ha_p10_R", "ha_p50_R", "ha_p90_R", "ha_bg_R"):
        tab[c].unit = u.R
    tab.meta.update(
        description="Extended targets for the ETC mission planning tools (etc.tools)",
        built=str(_dt.date.today()),
        sources=["HII: Sharpless 1959, VizieR VII/20; aliases: NGC/IC nebulae inside the region, Sinnott 1988, VizieR VII/118",
                 "PN: Acker et al. 1992, VizieR V/84; Hb flux and radius: Cahn, Kaler & "
                 "Stanghellini 1992, VizieR J/A+AS/94/399",
                 "SNR: Green 2019, VizieR VII/297", "GAL: RC3, de Vaucouleurs et al. 1991, VizieR VII/155",
                 "Halpha: Finkbeiner 2003, ApJS 146, 407 (SkyView 'H-Alpha Comp'), rayleighs, 6' resolution"])
    p = Path(path) if path else CATALOG_PATH
    p.parent.mkdir(parents=True, exist_ok=True)
    tab.write(p, format="ascii.ecsv", overwrite=True)
    global _CATALOG
    _CATALOG = None
    say(f"{len(tab)} targets written to {p}")
    return tab
