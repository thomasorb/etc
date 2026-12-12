"""
Éphémérides et observabilité de cibles depuis n'importe quel site (OMM par défaut).

Module autonome : il n'utilise pas Simulation. Documentation : docs/ephemeris.md ;
exemple : examples/ephemeris.ipynb.

    from etc.ephemeris import Site, Ephemeris, MoonConstraint, plot_night
    eph = Ephemeris(year=2027)                       # OMM, grille de 5 min sur l'année
    eph = Ephemeris(Site.maunakea(), year=2027)      # ou Site.at(lat, lon, alt), Site.from_name("Paranal")
    vis = eph.visibility("Cygnus Loop", min_alt=30 * u.deg)   # nom, SkyCoord ou "20h51m +30d40m"
    vis.t_vis_max()                                  # (Quantity h, date de la nuit)
    vis.season(2 * u.h)                              # mois observables >= 2 h/nuit
    vis.n_nights(3 * u.h)                            # nuits où un bloc de 3 h tient
    vis.hours_per_year()
    vis.best_window_airmass(3 * u.h)                 # masse d'air moyenne du meilleur bloc
    vis.plot_map(); vis.plot_hours()                 # carte annuelle, heures par nuit
    eph.plan(["M31", "NGC 891", ("W4", "2h45m +61d")], t_block=3 * u.h)   # tableau de planification
    eph.monthly_table([...])                         # heures médianes par nuit, cible × mois
    plot_night(["M31", "M33"], "2027-10-15")         # altitude pendant une nuit (OMM)
    plot_airmass_night(["M31", "M33"], "2027-10-15", max_airmass=1.3)   # masse d'air pendant une nuit
    eph.plot_airmass_year(["M1", "M31"], max_airmass=1.3)     # masse d'air nuit par nuit sur l'année
    eph.airmass_table(["M1", "M31"], max_airmass=1.3)         # masse d'air moyenne, cible × mois
    eph.visibility("M1", max_airmass=1.3)            # contrainte en masse d'air plutôt qu'en altitude

Conventions :
  - nuit astronomique : Soleil sous sun_alt (-18° par défaut) ;
  - une « nuit » est désignée par la date locale du soir (coupure à midi,
    heure solaire moyenne du site) ;
  - le temps observable d'une nuit est le plus long bloc CONTIGU où toutes
    les contraintes sont remplies (un cube ne se coupe pas) ; hours_per_year()
    somme au contraire tous les échantillons valides ;
  - Lune (MoonConstraint) : séparation > min_sep ET (Lune sous l'horizon OU
    fraction éclairée < max_illumination). Fraction éclairée
    (1 - cos ψ) / 2, ψ = élongation géocentrique Lune-Soleil ;
  - heures affichées : heure légale normale du site (Site.utc_offset_h, sans
    heure d'été), ou heure solaire moyenne si elle n'est pas donnée ;
  - pas de réfraction (comme AltAz d'astropy sans pression).

Calcul : Soleil, Lune (topocentrique) et temps sidéral apparent sont calculés
par astropy (éphémérides « builtin », sans téléchargement) sur une grille
grossière puis interpolés ; l'altitude des cibles vient de la formule
sin h = sin φ sin δ + cos φ cos δ cos H avec les coordonnées apparentes
(TETE) du milieu de l'année. Écart à AltAz d'astropy < 0,05° (tests), pour
un calcul d'une année en quelques secondes au lieu d'une minute.
"""

from __future__ import annotations

from dataclasses import dataclass
import datetime as _dt
import functools
import re
import warnings

import numpy as np
import astropy.units as u
from astropy.coordinates import TETE, EarthLocation, SkyCoord, get_body, get_sun
from astropy.time import Time

MONTHS_FR = ["janv.", "févr.", "mars", "avr.", "mai", "juin", "juil.", "août",
             "sept.", "oct.", "nov.", "déc."]


# ======================================================================
# Sites
# ======================================================================

@dataclass(frozen=True)
class Site:
    """Site d'observation. Longitude positive vers l'est.

    utc_offset_h : décalage de l'heure légale normale (sans heure d'été),
    utilisé seulement pour l'affichage des heures ; None = heure solaire
    moyenne (lon / 15).
    """
    name: str
    lat_deg: float
    lon_deg: float          # est positif
    height_m: float = 0.0
    utc_offset_h: float | None = None

    @property
    def location(self):
        return EarthLocation(lat=self.lat_deg * u.deg, lon=self.lon_deg * u.deg,
                             height=self.height_m * u.m)

    @property
    def tz_hours(self):
        """Décalage utilisé pour afficher l'heure locale (h)."""
        return self.lon_deg / 15.0 if self.utc_offset_h is None else float(self.utc_offset_h)

    @classmethod
    def at(cls, lat_deg, lon_deg, height_m=0.0, name=None, utc_offset_h=None):
        """N'importe quel point de la Terre (degrés, longitude est positive)."""
        name = name or f"{lat_deg:.3f}°, {lon_deg:.3f}°"
        return cls(name, float(lat_deg), float(lon_deg), float(height_m), utc_offset_h)

    @classmethod
    def omm(cls, height_m=1111.0):
        """Observatoire du Mont-Mégantic. Latitude et longitude de
        config.spiomm.orb (45,455° N, 71,153° O) ; altitude 1111 m
        (config.spiomm.orb donne 1100 m ; écart sans effet ici). HNE (UTC-5)."""
        return cls("OMM", 45.455, -71.153, height_m, -5.0)

    @classmethod
    def maunakea(cls):
        """Maunakea (CFHT) : 19,8253° N, 155,4689° O, 4204 m, HST (UTC-10)."""
        return cls("Maunakea (CFHT)", 19.8253, -155.4689, 4204.0, -10.0)

    cfht = maunakea

    @classmethod
    def paranal(cls):
        """Cerro Paranal (VLT) : 24,6272° S, 70,4048° O, 2635 m, UTC-4."""
        return cls("Paranal", -24.6272, -70.4048, 2635.0, -4.0)

    @classmethod
    def from_location(cls, location: EarthLocation, name="site", utc_offset_h=None):
        return cls(name, float(location.lat.deg), float(location.lon.deg),
                   float(location.height.to_value(u.m)), utc_offset_h)

    @classmethod
    def from_name(cls, name, utc_offset_h=None):
        """Site du registre d'astropy (EarthLocation.of_site : « Kitt Peak »,
        « Roque de los Muchachos », « lco »…). Le registre est téléchargé une
        fois puis gardé en cache ; hors ligne sans cache, utiliser Site.at()."""
        try:
            loc = EarthLocation.of_site(name)
        except Exception as e:     # UnknownSiteException, erreurs réseau
            if type(e).__name__ == "UnknownSiteException":
                raise ValueError(f"site « {name} » inconnu du registre d'astropy "
                                 f"(EarthLocation.get_site_names()) ; utiliser "
                                 f"Site.at(lat, lon, altitude, name)") from None
            raise RuntimeError(f"registre des sites d'astropy inaccessible ({e}) : "
                               f"hors ligne ? Utiliser Site.at(lat, lon, altitude, name)") from None
        return cls.from_location(loc, name, utc_offset_h)


@dataclass(frozen=True)
class MoonConstraint:
    min_sep: u.Quantity = 30 * u.deg
    max_illumination: float = 0.5


# ======================================================================
# Cibles
# ======================================================================

# Petit catalogue local (ICRS, J2000), pour travailler hors ligne. Les autres
# noms passent par SkyCoord.from_name (Sesame, réseau).
KNOWN_TARGETS = {
    "M1": "05h34m31.9s +22d00m52s",
    "M27": "19h59m36.3s +22d43m16s",
    "M31": "00h42m44.3s +41d16m09s",
    "M33": "01h33m50.9s +30d39m37s",
    "M42": "05h35m17.3s -05d23m28s",
    "M51": "13h29m52.7s +47d11m43s",
    "M57": "18h53m35.1s +33d01m45s",
    "M82": "09h55m52.7s +69d40m46s",
    "M87": "12h30m49.4s +12d23m28s",
    "NGC 891": "02h22m33.4s +42d20m57s",
    "NGC 6888": "20h12m07s +38d21m18s",
    "NGC 7000": "20h59m17s +44d31m44s",
    "Cygnus Loop": "20h51m +30d40m",
    "W4/W5": "2h45m +61d00m",
    "Virgo": "12h36m50s +13d10m",
}
_KNOWN = {re.sub(r"\s+", "", k).lower(): k for k in KNOWN_TARGETS}


def resolve(target):
    """Une cible -> (nom, SkyCoord ICRS).

    Accepte : SkyCoord ; (nom, SkyCoord ou chaîne de coordonnées) ;
    chaîne de coordonnées (« 20h51m +30d40m », « 312.75 30.67 » en degrés) ;
    nom (catalogue local KNOWN_TARGETS, puis SkyCoord.from_name).
    """
    if isinstance(target, SkyCoord):
        if not target.isscalar:
            raise ValueError("une seule cible ici ; resolve_many() pour un tableau")
        return target.to_string("hmsdms", precision=0), target.icrs
    if isinstance(target, (tuple, list)) and len(target) == 2 and isinstance(target[0], str):
        name, c = target
        return name, resolve(c)[1]
    if not isinstance(target, str):
        raise TypeError(f"cible non reconnue : {target!r}")
    key = re.sub(r"\s+", "", target).lower()
    if key in _KNOWN:
        name = _KNOWN[key]
        return name, SkyCoord(KNOWN_TARGETS[name], unit=(u.hourangle, u.deg))
    c = _parse_coords(target)
    if c is not None:
        return target, c
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            return target, SkyCoord.from_name(target).icrs
    except Exception as e:
        raise ValueError(
            f"résolution du nom « {target} » impossible ({type(e).__name__}) : nom inconnu "
            f"ou pas de réseau. Donner les coordonnées : (\"{target}\", \"20h51m +30d40m\") "
            f"ou SkyCoord(...)") from None


def _parse_coords(s):
    unit = (u.deg, u.deg) if re.fullmatch(r"\s*[-+]?[\d.]+\s+[-+]?[\d.]+\s*", s) else (u.hourangle, u.deg)
    try:
        return SkyCoord(s, unit=unit).icrs
    except Exception:
        return None


def resolve_many(targets):
    """Liste de cibles -> [(nom, SkyCoord)]. Accepte aussi un dict {nom: coord},
    un SkyCoord tableau ou une seule cible."""
    if isinstance(targets, dict):
        return [resolve((k, v)) for k, v in targets.items()]
    if isinstance(targets, SkyCoord):
        return [resolve(c) for c in np.atleast_1d(targets)] if not targets.isscalar else [resolve(targets)]
    if isinstance(targets, str) or (isinstance(targets, tuple) and len(targets) == 2
                                    and isinstance(targets[0], str)
                                    and not isinstance(targets[1], (tuple, list))
                                    and _looks_like_coord(targets[1])):
        return [resolve(targets)]
    return [resolve(t) for t in targets]


def _looks_like_coord(x):
    return isinstance(x, SkyCoord) or (isinstance(x, str) and _parse_coords(x) is not None)


# ======================================================================
# Calcul rapide (grille grossière d'astropy + interpolation)
# ======================================================================

def _interp_angle(x, xp, ang_rad):
    return np.interp(x, xp, np.unwrap(ang_rad)) % (2 * np.pi)


def _sun_moon_lst(mjd, location, coarse_h=1.0, moon_h=2.0):
    """RA/Dec apparents (TETE) du Soleil et de la Lune topocentrique, temps
    sidéral apparent local, interpolés sur mjd. Angles en radians."""
    lo, hi = mjd.min() - 0.2, mjd.max() + 0.2
    tc = Time(np.arange(lo, hi + coarse_h / 24, coarse_h / 24), format="mjd", scale="utc")
    tm = Time(np.arange(lo, hi + moon_h / 24, moon_h / 24), format="mjd", scale="utc")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sun = get_sun(tc).transform_to(TETE(obstime=tc))
        moon = get_body("moon", tm, location=location).transform_to(TETE(obstime=tm, location=location))
        lst = tc.sidereal_time("apparent", longitude=location.lon).to_value(u.rad)
    out = dict(
        sun_ra=_interp_angle(mjd, tc.mjd, sun.ra.rad),
        sun_dec=np.interp(mjd, tc.mjd, sun.dec.rad),
        moon_ra=_interp_angle(mjd, tm.mjd, moon.ra.rad),
        moon_dec=np.interp(mjd, tm.mjd, moon.dec.rad),
        lst=_interp_angle(mjd, tc.mjd, lst),
    )
    return out


def _alt(lat_rad, lst, ra, dec):
    """Altitude (rad) depuis le temps sidéral local et RA/Dec apparents."""
    s = np.sin(lat_rad) * np.sin(dec) + np.cos(lat_rad) * np.cos(dec) * np.cos(lst - ra)
    return np.arcsin(np.clip(s, -1, 1))


def _sep(ra1, dec1, ra2, dec2):
    c = np.sin(dec1) * np.sin(dec2) + np.cos(dec1) * np.cos(dec2) * np.cos(ra1 - ra2)
    return np.arccos(np.clip(c, -1, 1))


def _apparent(coord: SkyCoord, mjd):
    """RA/Dec apparents (TETE) d'une cible ICRS à la date mjd (rad)."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        t = coord.icrs.transform_to(TETE(obstime=Time(mjd, format="mjd")))
    return float(t.ra.rad), float(t.dec.rad)


def _as_date(date):
    if isinstance(date, str):
        return _dt.date.fromisoformat(date)
    if isinstance(date, _dt.datetime):
        return date.date()
    return date


def _date_mjd(date):
    """MJD entier (0 h) de la date civile `date`."""
    return int(round(Time(f"{_as_date(date).isoformat()}T00:00:00", scale="utc").mjd))


def _local_noon_mjd(date, site):
    """MJD (UTC) du midi solaire moyen local de la date civile `date`."""
    return _date_mjd(date) + 0.5 - site.lon_deg / 360.0


# ======================================================================
# Année d'éphémérides
# ======================================================================

class Ephemeris:
    """Grille temporelle d'une année au pas `step` depuis `site` (OMM par
    défaut), Soleil et Lune précalculés sur les instants de nuit astronomique."""

    def __init__(self, site: Site | None = None, year=None, step=5 * u.min, sun_alt=-18 * u.deg):
        site = Site.omm() if site is None else site
        year = _dt.date.today().year if year is None else int(year)
        self.site, self.year = site, year
        self.step = u.Quantity(step, u.min)
        self.sun_alt = u.Quantity(sun_alt, u.deg)
        self._lat = np.radians(site.lat_deg)
        off = site.lon_deg / 360.0                     # midi solaire moyen local
        t0 = Time(f"{year}-01-01T12:00:00", scale="utc").mjd - off
        t1 = Time(f"{year + 1}-01-01T12:00:00", scale="utc").mjd - off
        dt = self.step.to_value(u.day)
        mjd = np.arange(t0, t1, dt)
        g = _sun_moon_lst(mjd, site.location)
        sun_alt_all = _alt(self._lat, g["lst"], g["sun_ra"], g["sun_dec"])
        dark = sun_alt_all < self.sun_alt.to_value(u.rad)
        self.mjd = mjd[dark]
        self.night = np.floor(self.mjd + off - 0.5).astype(int)   # MJD local du soir
        self._lst = g["lst"][dark]
        self._moon_ra, self._moon_dec = g["moon_ra"][dark], g["moon_dec"][dark]
        self.moon_alt = np.degrees(_alt(self._lat, self._lst, self._moon_ra, self._moon_dec)) * u.deg
        elong = _sep(g["sun_ra"][dark], g["sun_dec"][dark], self._moon_ra, self._moon_dec)
        self.moon_illumination = (1 - np.cos(elong)) / 2
        self.nights = np.unique(np.floor(mjd + off - 0.5).astype(int))
        self.dark_hours_per_year = dark.sum() * self.step.to_value(u.h)
        self._mid_mjd = 0.5 * (t0 + t1)

    @property
    def times(self):
        return Time(self.mjd, format="mjd", scale="utc")

    def __repr__(self):
        return (f"Ephemeris({self.site.name}, {self.year}, pas {self.step:g}, "
                f"{self.dark_hours_per_year:.0f} h de nuit astronomique)")

    @functools.lru_cache(maxsize=256)
    def _target_alt(self, ra_deg, dec_deg):
        ra, dec = _apparent(SkyCoord(ra_deg * u.deg, dec_deg * u.deg), self._mid_mjd)
        return ra, dec, _alt(self._lat, self._lst, ra, dec)

    def visibility(self, target, min_alt=30 * u.deg, moon: MoonConstraint | None = None, max_airmass=None):
        """Observabilité d'une cible (nom, SkyCoord, chaîne de coordonnées ou
        (nom, coord)) : alt >= min_alt pendant la nuit astronomique, et
        contrainte de Lune facultative. max_airmass (ex. 1.3) remplace min_alt
        par l'altitude correspondante si elle est plus haute."""
        name, coord = resolve(target)
        ra, dec, alt = self._target_alt(float(coord.ra.deg), float(coord.dec.deg))
        min_alt = _min_alt(min_alt, max_airmass)
        ok = alt >= min_alt.to_value(u.rad)
        if moon is not None:
            sep = _sep(ra, dec, self._moon_ra, self._moon_dec)
            moon_ok = (self.moon_alt < 0 * u.deg) | (self.moon_illumination < moon.max_illumination)
            ok &= (sep > u.Quantity(moon.min_sep, u.rad).value) & moon_ok
        with np.errstate(divide="ignore"):
            airmass = np.where(alt > 0, 1 / np.sin(alt), np.inf)
        return Visibility(self, ok, airmass, coord, min_alt, moon, name=name, alt_deg=np.degrees(alt))

    # ------------------------------------------------------------------
    def plan(self, targets, t_block=3 * u.h, min_alt=30 * u.deg, moon: MoonConstraint | None = None,
             min_hours=None, frac=0.5, max_airmass=None):
        """Tableau de planification (astropy Table), une ligne par cible :
        heures par an, plus long bloc et sa date, nombre de nuits où un bloc
        de t_block tient, saison (mois où au moins `frac` des nuits offrent
        min_hours, t_block par défaut), masse d'air moyenne du meilleur bloc
        (médiane sur les nuits), masse d'air moyenne de tous les instants
        observables, masse d'air minimale et altitude maximale."""
        min_alt = _min_alt(min_alt, max_airmass)
        from astropy.table import Table
        t_block = u.Quantity(t_block, u.h)
        min_hours = t_block if min_hours is None else u.Quantity(min_hours, u.h)
        rows = []
        for name, c in resolve_many(targets):
            v = self.visibility((name, c), min_alt, moon)
            tmax, night = v.t_vis_max()
            rows.append(dict(
                cible=name,
                ra=c.ra.to_string(u.hourangle, sep=":", precision=0),
                dec=c.dec.to_string(u.deg, sep=":", precision=0, alwayssign=True),
                alt_max_deg=round(v.max_altitude(), 1),
                h_par_an=round(v.hours_per_year().value, 1),
                bloc_max_h=round(tmax.value, 2),
                nuit_bloc_max=str(night) if tmax.value > 0 else "—",
                nuits_bloc=v.n_nights(t_block),
                saison=Visibility.season_label(v.season(min_hours, frac)),
                masse_air_bloc=round(v.best_window_airmass(t_block), 3),
                masse_air_moy=round(v.mean_airmass(), 3),
                masse_air_min=round(v.min_airmass(), 3),
            ))
        tab = Table(rows=rows)
        tab.meta.update(site=self.site.name, year=self.year, t_block_h=t_block.value,
                        min_alt_deg=u.Quantity(min_alt, u.deg).value, moon=repr(moon))
        tab.rename_column("nuits_bloc", f"nuits_bloc_{t_block.value:g}h")
        return tab

    def monthly_table(self, targets, min_alt=30 * u.deg, moon: MoonConstraint | None = None,
                      stat="median", max_airmass=None):
        """Heures observables par nuit (plus long bloc), médiane (ou "max",
        "mean") par mois : astropy Table cible × mois."""
        from astropy.table import Table
        min_alt = _min_alt(min_alt, max_airmass)
        f = {"median": np.median, "max": np.max, "mean": np.mean}[stat]
        rows = []
        for name, c in resolve_many(targets):
            v = self.visibility((name, c), min_alt, moon)
            months = v._months()
            row = {"cible": name}
            row.update({MONTHS_FR[m - 1]: round(float(f(v.hours[months == m])), 1) for m in range(1, 13)})
            rows.append(row)
        tab = Table(rows=rows)
        tab.meta.update(site=self.site.name, year=self.year, stat=stat)
        return tab

    def plot_night(self, targets, date, **kw):
        """plot_night() sur le site de cette éphéméride."""
        kw.setdefault("site", self.site)
        return plot_night(targets, date, **kw)

    def plot_airmass_night(self, targets, date, **kw):
        """plot_airmass_night() sur le site de cette éphéméride."""
        kw.setdefault("site", self.site)
        return plot_airmass_night(targets, date, **kw)

    def airmass_year(self, targets, max_airmass=None, min_alt=0 * u.deg, moon: MoonConstraint | None = None):
        """Masse d'air de chaque cible, nuit par nuit, sur l'année.

        Renvoie un dict {"dates": [date du soir…], nom: {"min": …, "mean": …, "hours": …}} :
        - min : masse d'air minimale atteinte pendant la nuit astronomique (sans contrainte) ;
        - mean : masse d'air moyenne des instants observables (alt ≥ min_alt, X ≤ max_airmass,
          contrainte de Lune), NaN si la cible n'est pas observable cette nuit-là ;
        - hours : heures observables (somme des instants valides de la nuit)."""
        out = {"dates": [Time(n, format="mjd").to_datetime().date() for n in self.nights]}
        col = np.searchsorted(self.nights, self.night)
        n = len(self.nights)
        dt = self.step.to_value(u.h)
        for name, c in resolve_many(targets):
            v = self.visibility((name, c), min_alt, moon, max_airmass=max_airmass)
            X = v.airmass
            xmin = np.full(n, np.inf)
            np.minimum.at(xmin, col, X)
            cnt = np.bincount(col[v.ok], minlength=n)
            sx = np.bincount(col[v.ok], weights=X[v.ok], minlength=n)
            with np.errstate(invalid="ignore", divide="ignore"):
                mean = np.where(cnt > 0, sx / cnt, np.nan)
            out[name] = {"min": xmin, "mean": mean, "hours": cnt * dt}
        return out

    def airmass_table(self, targets, max_airmass=1.3, min_alt=0 * u.deg, moon: MoonConstraint | None = None):
        """Masse d'air moyenne des instants observables (X ≤ max_airmass), par
        cible × mois, plus l'année : astropy Table. NaN : jamais observable."""
        from astropy.table import Table
        ay = self.airmass_year(targets, max_airmass, min_alt, moon)
        months = np.array([d.month for d in ay["dates"]])
        rows = []
        for name in [k for k in ay if k != "dates"]:
            a = ay[name]
            row = {"cible": name}
            for m in range(1, 13):
                sel = (months == m) & (a["hours"] > 0)
                w = a["hours"][sel]
                row[MONTHS_FR[m - 1]] = round(float(np.sum(a["mean"][sel] * w) / w.sum()), 3) if w.sum() else np.nan
            w = a["hours"]
            ok = w > 0
            row["année"] = round(float(np.sum(a["mean"][ok] * w[ok]) / w[ok].sum()), 3) if ok.any() else np.nan
            row["h_par_an"] = round(float(w.sum()), 1)
            rows.append(row)
        tab = Table(rows=rows)
        tab.meta.update(site=self.site.name, year=self.year, max_airmass=max_airmass, moon=repr(moon))
        return tab

    def plot_airmass_year(self, targets, max_airmass=1.3, min_alt=0 * u.deg, moon: MoonConstraint | None = None,
                          ax=None, show_min=True, ylim=(1.0, 2.0)):
        """Masse d'air de chaque cible au cours de l'année : trait plein = masse
        d'air moyenne des instants observables (X ≤ max_airmass, Lune), pointillé
        = masse d'air minimale de la nuit (passage au méridien ou début/fin de nuit)."""
        import matplotlib.pyplot as plt
        import matplotlib.dates as mdates
        if ax is None:
            _, ax = plt.subplots(figsize=(10, 4.5))
        ay = self.airmass_year(targets, max_airmass, min_alt, moon)
        dates = ay["dates"]
        for i, name in enumerate(k for k in ay if k != "dates"):
            a = ay[name]
            col = f"C{i % 10}"
            ax.plot(dates, a["mean"], color=col, lw=1.8, label=name)
            if show_min:
                ax.plot(dates, np.where(np.isfinite(a["min"]), a["min"], np.nan), color=col, lw=0.8, ls=":")
        if max_airmass is not None:
            ax.axhline(max_airmass, color="C3", lw=0.8, ls="--", label=f"limite X = {max_airmass:g}")
        ax.set_ylim(*ylim)
        ax.invert_yaxis()
        ax.xaxis.set_major_locator(mdates.MonthLocator())
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%b"))
        ax.set_xlim(dates[0], dates[-1])
        ax.set_ylabel("masse d'air")
        ax.grid(alpha=0.3)
        ax.set_title(f"{self.site.name}, {self.year} : masse d'air moyenne des heures observables"
                     + (f" (X ≤ {max_airmass:g}" if max_airmass else " (")
                     + (", Lune)" if moon is not None else ")") + (" ; pointillé : minimum de la nuit" if show_min else ""),
                     fontsize=10)
        ax.legend(fontsize=8, loc="lower right", ncol=2)
        return ax


class Visibility:
    """Observabilité d'une cible : blocs contigus par nuit."""

    def __init__(self, eph: Ephemeris, ok, airmass, coord, min_alt, moon, name=None, alt_deg=None):
        self.eph, self.ok, self.airmass = eph, np.asarray(ok, bool), np.asarray(airmass, float)
        self.coord, self.min_alt, self.moon = coord, min_alt, moon
        self.name = name or coord.to_string("hmsdms", precision=0)
        self.alt = None if alt_deg is None else np.asarray(alt_deg, float)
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

    def __repr__(self):
        return (f"Visibility({self.name}, {self.eph.site.name} {self.eph.year}, alt >= {self.min_alt.to_value(u.deg):g}° : "
                f"{self.hours_per_year():.0f}/an, bloc max {self.t_vis_max()[0]:.1f})")

    # ------------------------------------------------------------------
    def _date(self, night):
        return Time(night, format="mjd").to_datetime().date()

    def _months(self):
        return np.array([self._date(n).month for n in self.eph.nights])

    @property
    def dates(self):
        """Date (soir) de chaque nuit de l'année, alignée sur self.hours."""
        return [self._date(n) for n in self.eph.nights]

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
        months = self._months()
        return {m: (int(np.sum(months == m)), float(np.median(self.hours[months == m])),
                    float(np.max(self.hours[months == m]))) for m in range(1, 13)}

    def season(self, min_hours=2 * u.h, frac=0.5):
        """Mois où au moins `frac` des nuits offrent un bloc >= min_hours."""
        t = u.Quantity(min_hours, u.h).value
        months = self._months()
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

    def mean_airmass(self):
        """Masse d'air moyenne de tous les instants observables de l'année."""
        return float(np.mean(self.airmass[self.ok])) if self.ok.any() else np.nan

    def max_altitude(self):
        """Altitude maximale (deg) atteinte pendant la nuit astronomique."""
        return float(np.max(self.alt)) if self.alt is not None and self.alt.size else np.nan

    # ------------------------------------------------------------------
    def plot_hours(self, t_block=None, ax=None):
        """Heures observables (plus long bloc) par nuit sur l'année."""
        import matplotlib.pyplot as plt
        import matplotlib.dates as mdates
        if ax is None:
            _, ax = plt.subplots(figsize=(9, 3.2))
        dates = self.dates
        dark = np.bincount(np.searchsorted(self.eph.nights, self.eph.night),
                           minlength=len(self.eph.nights)) * self.eph.step.to_value(u.h)
        ax.fill_between(dates, dark, color="0.88", step="mid", label="nuit astronomique")
        ax.plot(dates, self.hours, drawstyle="steps-mid", color="C0", label=f"{self.name} (alt ≥ {self.min_alt.to_value(u.deg):g}°)")
        if t_block is not None:
            ax.axhline(u.Quantity(t_block, u.h).value, color="C3", ls="--", lw=1,
                       label=f"bloc de {u.Quantity(t_block, u.h):g}")
        ax.xaxis.set_major_locator(mdates.MonthLocator())
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%b"))
        ax.set_ylabel("heures / nuit")
        ax.set_title(f"{self.name} depuis {self.eph.site.name}, {self.eph.year}")
        ax.legend(fontsize=8, loc="upper right")
        ax.set_xlim(dates[0], dates[-1])
        return ax

    def plot_map(self, ax=None, cmap="viridis"):
        """Carte annuelle : date (x) × heure locale (y), couleur = altitude
        quand la cible est observable, gris = nuit mais cible non observable,
        blanc = jour ou crépuscule."""
        import matplotlib.pyplot as plt
        import matplotlib.dates as mdates
        if ax is None:
            _, ax = plt.subplots(figsize=(9, 4))
        eph = self.eph
        dt_h = eph.step.to_value(u.h)
        # heure locale depuis midi de la veille : 0 = midi, 12 = minuit
        hloc = ((eph.mjd - eph.night) * 24 + eph.site.tz_hours - 12) % 24
        hloc_round = np.round(hloc / dt_h).astype(int)
        nb = int(round(24 / dt_h))
        col = np.searchsorted(eph.nights, eph.night)
        img = np.full((nb, len(eph.nights)), np.nan)
        dark = np.zeros_like(img, bool)
        r = np.clip(hloc_round, 0, nb - 1)
        dark[r, col] = True
        img[r[self.ok], col[self.ok]] = self.alt[self.ok]
        rows = np.flatnonzero(dark.any(axis=1))
        r0, r1 = max(rows.min() - 2, 0), min(rows.max() + 3, nb)
        x = mdates.date2num(self.dates + [self.dates[-1] + _dt.timedelta(days=1)])
        y = (np.arange(r0, r1 + 1) - 0.5) * dt_h + 12
        bg = np.where(dark[r0:r1], 0.8, 1.0)
        ax.pcolormesh(x, y, bg, cmap="gray", vmin=0, vmax=1, shading="flat")
        m = ax.pcolormesh(x, y, img[r0:r1], cmap=cmap, shading="flat",
                          vmin=self.min_alt.to_value(u.deg), vmax=90)
        plt.colorbar(m, ax=ax, label="altitude (°)", pad=0.01)
        ax.xaxis.set_major_locator(mdates.MonthLocator())
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%b"))
        ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v % 24:02.0f}h"))
        ax.invert_yaxis()
        tz = eph.site.utc_offset_h
        ax.set_ylabel("heure locale" + (f" (UTC{tz:+g})" if tz is not None else " (solaire moyenne)"))
        ax.set_title(f"{self.name} depuis {eph.site.name}, {eph.year} : alt ≥ {self.min_alt.to_value(u.deg):g}°"
                     + (", contrainte de Lune" if self.moon is not None else ""))
        return ax


# ======================================================================
# Une nuit
# ======================================================================

def airmass_from_alt(alt_deg):
    """Masse d'air sec z (∞ sous l'horizon), comme dans tout le module."""
    a = np.radians(np.asarray(alt_deg, float))
    with np.errstate(divide="ignore"):
        return np.where(a > 0, 1 / np.sin(a), np.inf)


def alt_from_airmass(X):
    """Altitude (Quantity, degrés) d'une masse d'air X (sec z)."""
    return np.degrees(np.arcsin(1 / float(X))) * u.deg


def _min_alt(min_alt, max_airmass):
    min_alt = u.Quantity(min_alt, u.deg)
    if max_airmass is None:
        return min_alt
    return max(min_alt, alt_from_airmass(max_airmass))


def night_track(targets, date, site: Site | None = None, step=2 * u.min):
    """Altitudes pendant la nuit qui commence le soir de `date` (chaîne
    « AAAA-MM-JJ » ou date) : dict avec les heures locales (h depuis minuit,
    négatives avant), altitude du Soleil, de la Lune, illumination de la Lune
    et altitude de chaque cible."""
    site = Site.omm() if site is None else site
    noon = _local_noon_mjd(date, site)
    mjd = np.arange(noon, noon + 1, u.Quantity(step, u.day).value)
    g = _sun_moon_lst(mjd, site.location, coarse_h=0.5, moon_h=1.0)
    lat = np.radians(site.lat_deg)
    out = dict(site=site, date=str(date), mjd=mjd,
               hour=(mjd - (_date_mjd(date) + 1 - site.tz_hours / 24)) * 24,   # h depuis minuit local
               sun_alt=np.degrees(_alt(lat, g["lst"], g["sun_ra"], g["sun_dec"])),
               moon_alt=np.degrees(_alt(lat, g["lst"], g["moon_ra"], g["moon_dec"])),
               moon_illumination=None,
               targets={})
    k = int(np.argmin(np.abs(out["hour"])))          # à minuit local
    out["moon_illumination"] = float((1 - np.cos(_sep(g["sun_ra"][k], g["sun_dec"][k],
                                                      g["moon_ra"][k], g["moon_dec"][k]))) / 2)
    for name, c in resolve_many(targets):
        ra, dec = _apparent(c, mjd.mean())
        out["targets"][name] = np.degrees(_alt(lat, g["lst"], ra, dec))
    return out


def airmass_night(targets, date, site: Site | None = None, step=2 * u.min):
    """Masse d'air des cibles pendant la nuit qui commence le soir de `date` :
    night_track() avec, en plus, "airmass" = {nom: X} (∞ sous l'horizon)."""
    tr = night_track(targets, date, site, step)
    tr["airmass"] = {n: airmass_from_alt(a) for n, a in tr["targets"].items()}
    return tr


def plot_airmass_night(targets, date, site: Site | None = None, max_airmass=1.3, ax=None, step=2 * u.min,
                       ylim=(1.0, 2.5)):
    """Courbe de masse d'air des cibles pendant une nuit (heure locale), avec
    les crépuscules, la limite max_airmass et l'altitude de la Lune (axe de droite)."""
    import matplotlib.pyplot as plt
    tr = airmass_night(targets, date, site, step)
    if ax is None:
        _, ax = plt.subplots(figsize=(8, 4.5))
    h, s = tr["hour"], tr["sun_alt"]
    for lim, a in ((0, 0.08), (-6, 0.16), (-12, 0.24), (-18, 0.36)):
        ax.fill_between(h, ylim[0], ylim[1], where=s < lim, color="midnightblue", alpha=a / 3, lw=0)
    for name, X in tr["airmass"].items():
        Xp = np.where(X <= ylim[1] * 1.05, X, np.nan)
        ok = (s < -18) & (X <= (max_airmass or np.inf))
        line, = ax.plot(h, Xp, lw=1, alpha=0.6)
        lab = name
        if ok.any():
            lab += f" ({ok.sum() * u.Quantity(step, u.h).value:.1f} h, X moy. {np.mean(X[ok]):.2f})"
        ax.plot(h, np.where(ok, X, np.nan), color=line.get_color(), lw=2.2, label=lab)
    if max_airmass is not None:
        ax.axhline(max_airmass, color="C3", lw=0.8, ls="--")
    night = s < 0
    ax.set_xlim(h[night].min() - 0.5, h[night].max() + 0.5)
    ax.set_ylim(*ylim)
    ax.invert_yaxis()
    ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v % 24:02.0f}h"))
    site = tr["site"]
    tz = site.utc_offset_h
    ax.set_xlabel("heure locale" + (f" (UTC{tz:+g})" if tz is not None else " (solaire moyenne)"))
    ax.set_ylabel("masse d'air")
    ax.grid(alpha=0.3)
    ax.set_title(f"{site.name}, nuit du {tr['date']} (trait épais : nuit astronomique"
                 + (f" et X ≤ {max_airmass:g})" if max_airmass else ")")
                 + f" ; Lune {100 * tr['moon_illumination']:.0f} %", fontsize=10)
    ax2 = ax.twinx()
    ax2.plot(h, tr["moon_alt"], color="0.5", ls="--", lw=0.8)
    ax2.set_ylim(0, 90)
    ax2.set_ylabel("altitude de la Lune (°)", color="0.4")
    ax.legend(fontsize=8, loc="lower center")
    return ax


def plot_night(targets, date, site: Site | None = None, min_alt=30 * u.deg, ax=None, step=2 * u.min):
    """Altitude des cibles pendant une nuit (heure locale), avec les
    crépuscules (Soleil à 0, -6, -12, -18°), la Lune et l'échelle de masse d'air."""
    import matplotlib.pyplot as plt
    tr = night_track(targets, date, site, step)
    if ax is None:
        _, ax = plt.subplots(figsize=(8, 4.5))
    h, s = tr["hour"], tr["sun_alt"]
    for lim, a in ((0, 0.08), (-6, 0.16), (-12, 0.24), (-18, 0.36)):
        ax.fill_between(h, 0, 90, where=s < lim, color="midnightblue", alpha=a, lw=0)
    for name, alt in tr["targets"].items():
        ax.plot(h, alt, label=name)
    ax.plot(h, tr["moon_alt"], color="0.5", ls="--",
            label=f"Lune ({100 * tr['moon_illumination']:.0f} % à minuit)")
    ax.axhline(u.Quantity(min_alt, u.deg).value, color="C3", lw=0.8, ls=":")
    night = s < 0
    ax.set_xlim(h[night].min() - 0.5, h[night].max() + 0.5)
    ax.set_ylim(0, 90)
    ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v % 24:02.0f}h"))
    site = tr["site"]
    tz = site.utc_offset_h
    ax.set_xlabel("heure locale" + (f" (UTC{tz:+g})" if tz is not None else " (solaire moyenne)"))
    ax.set_ylabel("altitude (°)")
    ax.set_title(f"{site.name}, nuit du {tr['date']}")
    sec = ax.secondary_yaxis("right", functions=(lambda a: a, lambda a: a))
    am = np.array([1.0, 1.1, 1.2, 1.5, 2.0, 3.0])
    sec.set_yticks(np.degrees(np.arcsin(1 / am)))
    sec.set_yticklabels([f"{x:g}" for x in am])
    sec.set_ylabel("masse d'air")
    ax.legend(fontsize=8, loc="upper right")
    return ax
