"""
Éphémérides et observabilité d'une cible depuis un site (astropy).

    from etc.ephemeris import Site, Ephemeris, MoonConstraint
    eph = Ephemeris(Site.omm(), year=2031)            # grille de 5 min sur l'année
    vis = eph.visibility(SkyCoord("20h51m +30d40m"), min_alt=30 * u.deg)
    vis.t_vis_max()                                  # (Quantity h, date de la nuit)
    vis.season(2 * u.h)                              # mois observables >= 2 h/nuit
    vis.n_nights(3 * u.h)                            # nuits où un bloc de 3 h tient
    vis.hours_per_year()
    vis.best_window_airmass(3 * u.h)                 # masse d'air moyenne du cube

Conventions :
  - nuit astronomique : Soleil sous sun_alt (-18° par défaut) ;
  - une « nuit » est désignée par la date locale du soir (coupure à midi,
    heure solaire moyenne du site) ;
  - le temps observable d'une nuit est le plus long bloc CONTIGU où toutes
    les contraintes sont remplies (un cube ne se coupe pas) ; hours_per_year()
    somme au contraire tous les échantillons valides ;
  - Lune (MoonConstraint) : séparation > min_sep ET (Lune sous l'horizon OU
    fraction éclairée < max_illumination). Fraction éclairée
    (1 - cos ψ) / 2, ψ = élongation géocentrique Lune-Soleil.
  - Soleil et Lune : éphémérides « builtin » d'astropy (précision de
    l'ordre de la minute d'arc, suffisante ici, pas de téléchargement).
"""

from __future__ import annotations

from dataclasses import dataclass
import functools
import warnings

import numpy as np
import astropy.units as u
from astropy.coordinates import AltAz, EarthLocation, SkyCoord, get_body, get_sun
from astropy.time import Time

MONTHS_FR = ["janv.", "févr.", "mars", "avr.", "mai", "juin", "juil.", "août",
             "sept.", "oct.", "nov.", "déc."]


@dataclass(frozen=True)
class Site:
    name: str
    lat_deg: float
    lon_deg: float          # est positif
    height_m: float

    @property
    def location(self):
        return EarthLocation(lat=self.lat_deg * u.deg, lon=self.lon_deg * u.deg,
                             height=self.height_m * u.m)

    @classmethod
    def omm(cls, height_m=1111.0):
        """Observatoire du Mont-Mégantic. Latitude et longitude de
        config.spiomm.orb (45,455° N, 71,153° O) ; altitude 1111 m
        (config.spiomm.orb donne 1100 m ; écart sans effet ici)."""
        return cls("OMM", 45.455, -71.153, height_m)


@dataclass(frozen=True)
class MoonConstraint:
    min_sep: u.Quantity = 30 * u.deg
    max_illumination: float = 0.5


class Ephemeris:
    """Grille temporelle d'une année au pas `step`, Soleil et Lune
    précalculés sur les instants de nuit astronomique."""

    def __init__(self, site: Site, year=2031, step=5 * u.min, sun_alt=-18 * u.deg):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")      # ERFA « dubious year », IERS : sans effet ici
            self._init(site, year, step, sun_alt)

    def _init(self, site, year, step, sun_alt):
        self.site, self.year = site, int(year)
        self.step = u.Quantity(step, u.min)
        self.sun_alt = u.Quantity(sun_alt, u.deg)
        off = site.lon_deg / 360.0                     # midi solaire moyen local
        t0 = Time(f"{year}-01-01T12:00:00", scale="utc").mjd - off
        t1 = Time(f"{year + 1}-01-01T12:00:00", scale="utc").mjd - off
        dt = self.step.to_value(u.day)
        mjd = np.arange(t0, t1, dt)
        times = Time(mjd, format="mjd", scale="utc")
        frame = AltAz(obstime=times, location=site.location)
        sun = get_sun(times)
        sun_alt_all = sun.transform_to(frame).alt
        dark = sun_alt_all < self.sun_alt
        self.mjd = mjd[dark]
        self.times = times[dark]
        self.night = np.floor(self.mjd + off - 0.5).astype(int)   # MJD local du soir
        self._frame = AltAz(obstime=self.times, location=site.location)
        moon = get_body("moon", self.times, location=site.location)
        self.moon_altaz = moon.transform_to(self._frame)
        sun_d = sun[dark]
        elong = sun_d.separation(moon)
        self.moon_illumination = (1 - np.cos(elong.to_value(u.rad))) / 2
        self._moon_gcrs = moon
        self.nights = np.unique(np.floor(mjd + off - 0.5).astype(int))
        self.dark_hours_per_year = dark.sum() * self.step.to_value(u.h)

    @functools.lru_cache(maxsize=64)
    def _altaz(self, ra_deg, dec_deg):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            return SkyCoord(ra_deg * u.deg, dec_deg * u.deg).transform_to(self._frame)

    def visibility(self, coord, min_alt=30 * u.deg, moon: MoonConstraint | None = None):
        coord = coord if isinstance(coord, SkyCoord) else SkyCoord(coord)
        aa = self._altaz(float(coord.icrs.ra.deg), float(coord.icrs.dec.deg))
        ok = aa.alt >= u.Quantity(min_alt, u.deg)
        if moon is not None:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                sep = aa.separation(self.moon_altaz)
            moon_ok = (self.moon_altaz.alt < 0 * u.deg) | (self.moon_illumination < moon.max_illumination)
            ok &= (sep > moon.min_sep) & moon_ok
        return Visibility(self, ok, aa.secz.value, coord, u.Quantity(min_alt, u.deg), moon)


class Visibility:
    """Observabilité d'une cible : blocs contigus par nuit."""

    def __init__(self, eph: Ephemeris, ok, airmass, coord, min_alt, moon):
        self.eph, self.ok, self.airmass = eph, np.asarray(ok, bool), np.asarray(airmass, float)
        self.coord, self.min_alt, self.moon = coord, min_alt, moon
        dt = eph.step.to_value(u.h)
        # découpe en nuits, puis plus long bloc contigu (pas de saut > 1,5 pas)
        self._blocks = {}
        idx = np.flatnonzero(self.ok)
        nights = eph.night[idx]
        for nt in np.unique(nights):
            ii = idx[nights == nt]
            cut = np.flatnonzero(np.diff(eph.mjd[ii]) > 1.5 * eph.step.to_value(u.day)) + 1
            runs = np.split(ii, cut)
            self._blocks[nt] = max(runs, key=len)
        self.hours = np.array([len(self._blocks.get(nt, [])) * dt for nt in eph.nights])

    # ------------------------------------------------------------------
    def _date(self, night):
        return Time(night, format="mjd").to_datetime().date()

    def t_vis_max(self):
        i = int(np.argmax(self.hours))
        return self.hours[i] * u.h, self._date(self.eph.nights[i])

    def n_nights(self, t_cube):
        t = u.Quantity(t_cube, u.h).value
        return int(np.sum(self.hours >= t - 1e-9))

    def hours_per_year(self):
        return self.ok.sum() * self.eph.step.to_value(u.h) * u.h

    def monthly(self):
        """{mois 1..12 : (nuits, médiane h/nuit, max h/nuit)}"""
        months = np.array([self._date(n).month for n in self.eph.nights])
        return {m: (int(np.sum(months == m)), float(np.median(self.hours[months == m])),
                    float(np.max(self.hours[months == m]))) for m in range(1, 13)}

    def season(self, min_hours=2 * u.h, frac=0.5):
        """Mois où au moins `frac` des nuits offrent un bloc >= min_hours."""
        t = u.Quantity(min_hours, u.h).value
        months = np.array([self._date(n).month for n in self.eph.nights])
        return [m for m in range(1, 13)
                if np.mean(self.hours[months == m] >= t - 1e-9) >= frac]

    @staticmethod
    def season_label(months):
        return ", ".join(MONTHS_FR[m - 1] for m in months) if months else "—"

    def best_window_airmass(self, t_cube):
        """Médiane, sur les nuits où le cube tient, de la plus petite masse
        d'air moyenne d'une fenêtre contiguë de durée t_cube."""
        n = max(1, int(round(u.Quantity(t_cube, u.h).value / self.eph.step.to_value(u.h))))
        out = []
        for blk in self._blocks.values():
            if len(blk) >= n:
                cs = np.concatenate(([0.0], np.cumsum(self.airmass[blk])))
                out.append(np.min((cs[n:] - cs[:-n]) / n))
        return float(np.median(out)) if out else np.nan

    def min_airmass(self):
        return float(np.min(self.airmass[self.ok])) if self.ok.any() else np.nan
