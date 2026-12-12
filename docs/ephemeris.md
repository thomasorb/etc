# `etc.ephemeris` : observabilité et plan d'observation

Module autonome de l'ETC (il n'utilise pas `Simulation`). Il dit quand et combien de temps des cibles sont
observables depuis un site. Le site par défaut est l'OMM, mais n'importe quel point de la Terre fonctionne. Il
produit les tableaux et les figures utiles pour établir un plan d'observation.

Exemple complet : [`examples/ephemeris.ipynb`](../examples/ephemeris.ipynb).

```python
import astropy.units as u
from etc.ephemeris import Ephemeris, Site, MoonConstraint, plot_night

eph = Ephemeris(year=2027)                     # OMM, nuits astronomiques de 2027, pas de 5 min (≈ 4 s)
eph.plan(["M31", "NGC 891", "Cygnus Loop"], t_block=3 * u.h)     # tableau de planification
eph.monthly_table(["M31", "NGC 891"])          # heures par nuit, cible × mois
vis = eph.visibility("NGC 891", min_alt=30 * u.deg, moon=MoonConstraint())
vis.plot_map()                                 # carte annuelle date × heure
plot_night(["M31", "M33"], "2027-10-15")       # altitudes pendant une nuit
```

## Sites

| Appel | Site |
|---|---|
| `Site.omm()` (défaut) | Mont-Mégantic, 45,455° N, 71,153° O, 1111 m, HNE (UTC−5) |
| `Site.maunakea()` = `Site.cfht()` | Maunakea (CFHT), 19,8253° N, 155,4689° O, 4204 m, UTC−10 |
| `Site.paranal()` | Paranal, 24,6272° S, 70,4048° O, 2635 m, UTC−4 |
| `Site.at(lat, lon, altitude_m, name=…, utc_offset_h=…)` | n'importe quel point (degrés, longitude **est positive**) |
| `Site.from_name("Kitt Peak")` | registre d'astropy (`EarthLocation.get_site_names()`), téléchargé une fois puis en cache |
| `Site.from_location(EarthLocation, name)` | depuis un `EarthLocation` |

Hors ligne sans cache, `Site.from_name` lève une erreur qui renvoie vers `Site.at`. `utc_offset_h` ne sert qu'à
l'affichage des heures. C'est l'heure légale normale, sans heure d'été. Sans `utc_offset_h`, on affiche l'heure
solaire moyenne (lon/15).

## Cibles

Toutes les fonctions acceptent une cible sous l'une de ces formes :

- un nom : d'abord le petit catalogue local `KNOWN_TARGETS` (M1, M27, M31, M33, M42, M51, M57, M82, M87,
  NGC 891, NGC 6888, NGC 7000, Cygnus Loop, W4/W5, Virgo ; espaces et casse ignorés), sinon `SkyCoord.from_name`
  (Sesame, réseau). Hors ligne, l'erreur indique comment donner les coordonnées ;
- des coordonnées : `"20h51m +30d40m"` (h/°), `"312.75 30.67"` (degrés) ou un `SkyCoord` ;
- un couple `(nom, coordonnées)`, pour nommer une cible hors catalogue : `("W4", "2h45m +61d")`.

Une liste de cibles peut mélanger ces formes. On peut aussi passer un dict `{nom: coordonnées}` ou un `SkyCoord`
tableau. `resolve(cible)` renvoie `(nom, SkyCoord)`.

## Année : `Ephemeris(site=None, year=None, step=5 min, sun_alt=-18°)`

L'objet calcule une fois les instants de nuit astronomique de l'année (Soleil sous `sun_alt`), ainsi que la Lune
et le temps sidéral. Une « nuit » porte la date locale du soir. `year=None` prend l'année en cours.

| Méthode | Résultat |
|---|---|
| `eph.visibility(cible, min_alt=30°, moon=None, max_airmass=None)` | objet `Visibility` (ci-dessous) ; `max_airmass=1.3` impose X ≤ 1,3 (remplace `min_alt` s'il est plus contraignant), comme dans `plan` et `monthly_table` |
| `eph.plan(cibles, t_block=3 h, min_alt=30°, moon=None, min_hours=None, frac=0.5)` | `astropy.table.Table`, une ligne par cible (voir ci-dessous) |
| `eph.monthly_table(cibles, min_alt, moon, stat="median")` | `Table` cible × mois : heures observables par nuit (médiane, `"max"` ou `"mean"`) |
| `eph.plot_night(cibles, date)`, `eph.plot_airmass_night(cibles, date)` | figures d'une nuit sur le site de l'éphéméride |
| `eph.airmass_year(cibles, max_airmass=None, min_alt=0°, moon=None)` | dict : `dates` (une par nuit) et, par cible, `min` (masse d'air minimale de la nuit), `mean` (moyenne des instants observables, NaN si aucun) et `hours` |
| `eph.airmass_table(cibles, max_airmass=1.3, moon=None)` | `Table` cible × mois : masse d'air moyenne des heures observables, plus `année` (pondérée par les heures) et `h_par_an` |
| `eph.plot_airmass_year(cibles, max_airmass=1.3, moon=None, show_min=True)` | masse d'air nuit par nuit sur l'année : moyenne des heures observables (trait plein), minimum de la nuit (pointillé) |
| `eph.dark_hours_per_year`, `eph.moon_alt`, `eph.moon_illumination`, `eph.times` | grandeurs brutes, une valeur par instant de nuit |

**Colonnes de `plan`** :

- `cible`, `ra`, `dec` ;
- `alt_max_deg` : altitude maximale pendant la nuit astronomique ;
- `h_par_an` : somme de tous les instants valides ;
- `bloc_max_h` et `nuit_bloc_max` : plus long bloc contigu de l'année et sa date ;
- `nuits_bloc_<t>h` : nombre de nuits où un bloc de `t_block` tient ;
- `saison` : mois où au moins `frac` des nuits offrent un bloc ≥ `min_hours` (`t_block` par défaut) ;
- `masse_air_bloc` : masse d'air moyenne du meilleur bloc de `t_block`, en médiane sur les nuits où il tient ;
- `masse_air_moy` : masse d'air moyenne de tous les instants observables de l'année ;
- `masse_air_min` : masse d'air la plus basse atteinte pendant les instants observables.

Les paramètres sont dans `tab.meta`. Pour l'exporter : `tab.write("plan.csv")` ou `tab.to_pandas()`.

## `Visibility`

| Méthode | Résultat |
|---|---|
| `t_vis_max()` | (plus long bloc contigu de l'année, date de la nuit) |
| `n_nights(t)` | nuits où un bloc ≥ t tient |
| `hours_per_year()` | somme de tous les instants valides |
| `season(min_hours=2 h, frac=0.5)`, `Visibility.season_label(mois)` | mois favorables, et leur libellé |
| `monthly()` | {mois : (nuits, médiane h/nuit, max h/nuit)} |
| `best_window_airmass(t)`, `min_airmass()`, `mean_airmass()`, `max_altitude()` | masse d'air et altitude |
| `hours`, `dates` | plus long bloc de chaque nuit et date de chaque nuit |
| `plot_map(ax=None)` | carte annuelle : date × heure locale, couleur = altitude quand la cible est observable, gris = nuit sans la cible |
| `plot_hours(t_block=None, ax=None)` | heures observables par nuit sur l'année, sur fond de durée de la nuit |

## Une nuit : `plot_night(cibles, date, site=None, min_alt=30°)`, `night_track(...)`

`date` est le soir de la nuit (`"2027-10-15"`). La figure montre l'altitude de chaque cible en heure locale, avec :

- les crépuscules civil, nautique et astronomique ;
- la Lune et sa fraction éclairée à minuit ;
- l'altitude minimale ;
- une échelle de masse d'air à droite.

`night_track` renvoie les mêmes données dans un dict :

- `hour` : heures depuis minuit local, négatives avant minuit ;
- `sun_alt`, `moon_alt` ;
- `moon_illumination` ;
- `targets` : {nom : altitude}.

## Masse d'air d'une nuit : `plot_airmass_night(cibles, date, site=None, max_airmass=1.3)`, `airmass_night(...)`

`airmass_night` renvoie `night_track` avec en plus `airmass` = {cible : X (sec z, ∞ sous l'horizon)}.
`plot_airmass_night` trace la masse d'air de chaque cible en fonction de l'heure locale (axe inversé), avec les
crépuscules et l'altitude de la Lune sur l'axe de droite. Le trait est épais pendant la nuit astronomique quand
X ≤ `max_airmass`, et la légende donne ces heures et leur masse d'air moyenne. `alt_from_airmass(X)` et
`airmass_from_alt(alt)` convertissent l'une en l'autre.

```python
from etc.ephemeris import Ephemeris, MoonConstraint, plot_airmass_night
plot_airmass_night(["M1", "M31", "Cygnus Loop"], "2027-10-15", max_airmass=1.3)
eph = Ephemeris(year=2027)
eph.plot_airmass_year(["M1", "M31"], max_airmass=1.3, moon=MoonConstraint())
eph.airmass_table(["M1", "M31"], max_airmass=1.3)
```

## Conventions et précision

- **Temps observable d'une nuit :** le plus long bloc **contigu** où toutes les contraintes tiennent, parce qu'un
  cube ne se coupe pas. `hours_per_year()` somme au contraire tous les instants valides.
- **Lune (`MoonConstraint(min_sep=30°, max_illumination=0.5)`) :** séparation > `min_sep` et, en plus, Lune sous
  l'horizon ou fraction éclairée < `max_illumination`. La fraction éclairée vaut (1 − cos ψ)/2, ψ étant l'élongation
  Lune-Soleil.
- **Réfraction :** non prise en compte, comme dans `AltAz` d'astropy sans pression.
- **Méthode de calcul :** astropy calcule le Soleil, la Lune topocentrique et le temps sidéral apparent sur une
  grille grossière (1 h et 2 h, éphémérides « builtin », sans téléchargement), puis le module les interpole.
  L'altitude d'une cible vient de sin h = sin φ sin δ + cos φ cos δ cos H, avec ses coordonnées apparentes (TETE)
  du milieu de l'année.
- **Précision :** l'écart à `AltAz` d'astropy est inférieur à 0,05° (testé). Une année au pas de 5 min prend
  ≈ 4 s, contre ≈ 40 s en calcul direct. Le comparatif C1 v5 (`run_c1_v5.py`, OMM 2031) est reproduit : mêmes
  blocs maximaux, heures par an à 0,1 h près sans Lune et à 0,5 % près avec la Lune.
- **Tests :** `tests/test_ephemeris.py`.
