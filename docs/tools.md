# `etc.tools` : planification de mission

Trois outils pour préparer une observation, accessibles depuis Jupyter avec un seul import. Exemple complet et
exécutable : [`examples/tools.ipynb`](../examples/tools.ipynb).

```python
from etc import tools

sim = tools.get_cube_params("thesee", 3500, "SN23", 3)     # imprime les paramètres du servo, renvoie une Simulation
sim.set(target="planetary_nebula", oiii=1e-15).run()
tools.compare_targets(sim)                                  # SNR pour plusieurs types de région

tools.get_target_ephemeris("omm", "26/11/30", "NGC7635")    # masse d'air pendant une nuit
tools.get_target_ephemeris("omm", "26/11", "NGC7635")       # nuit par nuit sur un mois
tools.get_targets_list("omm", "26/11/30")                   # cibles étendues observables
```

## Défauts par instrument

Comme `Simulation`, tout part du nom de l'instrument (`tools.INSTRUMENTS`) ; chaque défaut se change par mot-clé, et
tout autre mot-clé est une surcharge de `Simulation` (`airmass=1.1`, `sky="omm_zenith"`, `detector__dark=0.002`…).

| | `thesee` | `sitelle` |
|---|---|---|
| préréglage `Simulation` | `thesee` | `sitelle` |
| site | OMM | Maunakea |
| ciel, masse d'air | `omm_reference`, 1,2 | préréglage, 1,2 |
| R, filtre, pose | 3500 (à Hα), SN23, 3 h | 5000, SN3, 3 h |
| mode, caméra | continu, `pc` (HNü 1024) | step, `ccd` |
| passages, suréchantillonnage | 2, 4 | 1, — |
| élément spatial | 4 × 4 pixels natifs = 4 × `PIXSCALE` d'ORB = 1,43″ | préréglage |

## `get_cube_params(instrument, R, filter, exposure_time, observation_mode, camera_mode, npass, oversampling, frame_rate, element_pixels, verbose, **overrides)`

- `exposure_time` : heures (ou une `Quantity`), pose sur la cible sans les frais. `exposition_time=` est accepté.
- `observation_mode` : `"continuous"` (ou `"continous"`) ou `"step"`.
- `npass` : passages sur la plage d'OPD dans un même cube (1 aller, 2 aller-retour…). Change la vitesse du servo,
  pas le SNR. En step-scan, 1 par défaut.
- `frame_rate` : cadence de la caméra en `pc`/`em` ; défaut = cadence plein cadre de la caméra (fichier caméra d'ORB,
  16,7 im/s pour la HNü 1024). Jamais sous `tools.FRAME_RATE_MIN` = 16,7 im/s (erreur). La caméra tourne à cadence
  fixe quelle que soit la vitesse de balayage : nombre d'images par échantillon non entier (nouvelle politique
  `frame_policy="fixed"` de `ScanningInterferometer`, détecteur `FixedRateDetector`).
- Avertissement si un échantillon dure moins d'une image (balayage trop rapide).

Le rapport (`sim.cube_params`, un `CubeParams` ; `as_dict()`) donne : pas de Nyquist et pas suréchantillonné, nombre
d'échantillons et indice du ZPD, OPD min / max, durée d'un passage, temps par échantillon, vitesse de balayage, cadence
et images par échantillon, frais et durée totale, résolution à Hα et [O III]. Deux échelles d'OPD :

- **effective** (centre du champ, θ = `OFF_AXIS_ANGLE_CENTER` d'ORB) : celle de l'échantillonnage spectral, utilisée
  par l'ETC et ORB ;
- **axe optique** (servo) : × 1/cos θ. Pour SITELLE en SN3, on retrouve le pas nominal d'ORB (2943 nm).

`compare_targets(sim, scenarios=None)` : tableau du SNR de chaque raie pour une série de scénarios
(`{étiquette: surcharges}`), par défaut `tools.DEFAULT_SCENARIOS` (brillances de sonde de 1e-16 à 1e-14
erg/s/cm²/arcsec², pas des mesures).

## Dates

`tools.parse_dates` : `"26/11/30"` ou `"2026-11-30"` (une nuit, désignée par la date du soir) ; `"26/11"` (un mois) ;
`"26"` ou `"2026"` (une année) ; `("26/11/20", "27/01")`, `"26/11/01..26/11/10"` (plage inclusive). Année à deux
chiffres = 20AA.

## `get_target_ephemeris(site, date, target, max_airmass=1.5, plot=True)`

- une nuit : courbe de masse d'air en heure locale (`plot_airmass_night` d'`etc.ephemeris`), tableau toutes les 2 min ;
- plusieurs nuits : par nuit et par cible, meilleure masse d'air et son heure, heures avec X ≤ `max_airmass` en nuit
  astronomique, masse d'air moyenne de ces heures, début et fin de la fenêtre, illumination de la Lune ; la figure
  montre la fenêtre observable (date × heure locale) et la masse d'air.

`target` : nom, `(nom, coordonnées)`, `SkyCoord`, ou une liste. Les noms sont cherchés dans le catalogue local
(`KNOWN_TARGETS` d'`etc.ephemeris`, puis le catalogue de cibles, alias compris : `NGC 7635` → Sh2-162), puis Sesame,
miroir CfA en premier (le CDS est parfois indisponible), avec un cache en mémoire.

## `get_targets_list(site, date, max_airmass=1.5, min_size=1.0, types=None, min_hours=0, ...)`

Cibles dont la masse d'air passe sous `max_airmass` pendant la nuit astronomique de la période, et de taille ≥
`min_size` (arcmin). La demande initiale disait « masse d'air max > 1,5 » ; c'est lu comme « meilleure masse d'air
atteinte < 1,5 ».

Colonnes : `name`, `aliases`, `id`, `type` (HII, PN, SNR, GAL), `ra`, `dec`, `size_arcmin`, `airmass_min` (meilleure
masse d'air de la période, nuit et heure), `hours` (somme sur la période) et `hours_best_night`, `airmass_mean`
(moyenne des heures observables), puis la brillance :

| colonne | sens |
|---|---|
| `ha_sb_p10`, `ha_sb_p50`, `ha_sb_p90` | brillance Hα (erg/s/cm²/arcsec²) dans l'objet, percentiles 10, 50, 90, carte de Finkbeiner (2003) |
| `ha_sb_bg` | fond local (anneau de 1 à 2 rayons) sur la même carte |
| `hb_sb` | PN : Hβ moyen = flux / (π r²), Cahn, Kaler & Stanghellini (1992), non corrigé du rougissement |
| `sh2_class` | classe de brillance de Sharpless (1 faible, 3 brillante ; 0 = sans objet) |
| `radio_Jy` | SNR : flux à 1 GHz (Green) |
| `gal_sb_B` | galaxies : brillance moyenne en B dans l'ouverture effective, RC3 (mag/arcsec²) |

Limites : la carte de Finkbeiner a une résolution de 6′ ; les petits objets et les cœurs brillants sont dilués, et
l'avant-plan diffus est inclus (comparer à `ha_sb_bg`). Pour les PN, `hb_sb` est bien meilleur. Les galaxies n'ont pas
de brillance en raie d'émission dans ces catalogues.

## Catalogue de cibles

`etc/data/catalogs/targets.ecsv` (livré, ~15 000 objets, δ ≥ −40°, taille ≥ 1′). Pourquoi ces sources : ce sont les
catalogues de référence, homogènes et complets sur tout le ciel nord, de chaque classe d'objets étendus à raies
d'émission que THÉSÉE vise (régions HII, nébuleuses planétaires, restes de supernova), plus les galaxies proches ; la
carte Hα de Finkbeiner donne une brillance mesurée de façon uniforme pour tous les objets galactiques.

| type | catalogue (VizieR) |
|---|---|
| HII | Sharpless (1959), VII/20 ; noms usuels par Sesame |
| PN | Acker et al. (1992), V/84 ; Cahn, Kaler & Stanghellini (1992), J/A+AS/94/399 |
| SNR | Green (2019), VII/297 |
| GAL | RC3, de Vaucouleurs et al. (1991), VII/155 (D25 ≥ 1′) |
| Hα | Finkbeiner (2003, ApJS 146, 407), SkyView « H-Alpha Comp », rayleighs |

Reconstruction (réseau, ~10 min) : `tools.build_target_catalog()` ; compléter les Hα manquants et les alias :
`tools.update_target_catalog()`. Les requêtes VizieR essaient plusieurs miroirs (`tools.VIZIER_MIRRORS`).
