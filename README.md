# ETC spectro / FTS (THÉSÉE, SITELLE, SpIOMM)

Calculateur de temps de pose pour spectro-imageurs à transformée de Fourier (step-scan et balayage continu) et
spectrographes IFU. Toutes les grandeurs portent des unités `astropy`. Le paquet `etc/` est la bibliothèque, et
`Simulation` en est le point d'entrée. Les études qui l'utilisent sont hors du dépôt (voir « Études »).

```
etc/                    bibliothèque (point d'entrée : simulation.py, voir « Simulation »)
  data/simulation/      préréglages YAML de Simulation (thesee, thesee_stepscan, sitelle, lvm)
  data/                 ciels SkyCalc (sky/dark.fits, grey.fits) ; catalogs/targets.ecsv (cibles de etc.tools) ;
                        les données d'instrument sont dans ORB
  tools.py              planification de mission : paramètres de cube (servo), masse d'air, listes de cibles
  orb_data.py           lecture des données d'instrument d'ORB (configs, courbes, filtres, caméras)
examples/               exemple_simulation.py (Simulation), courbes_throughput.py, exemple_bas_niveau.py (API des classes)
                        ephemeris.ipynb (plan d'observation, indépendant de Simulation), tools.ipynb (etc.tools)
docs/                   ephemeris.md, tools.md
tests/                  pytest (test_verif_etc.py = vérification complète, test_simulation.py, test_cadence.py…)
pyproject.toml          paquet installable (pip install -e .)
```

## Exemples

| fichier | contenu |
|---|---|
| [`examples/tools.ipynb`](examples/tools.ipynb) | planification de mission (`etc.tools`) : paramètres de cube pour le servo, masse d'air, listes de cibles, SNR |
| [`examples/ephemeris.ipynb`](examples/ephemeris.ipynb) | observabilité et plan d'observation (`etc.ephemeris`) |
| [`examples/exemple_simulation.py`](examples/exemple_simulation.py) | `Simulation` : préréglages, surcharges, SNR, figures, fit ORB |
| [`examples/courbes_throughput.py`](examples/courbes_throughput.py) | courbes de transmission de l'instrument |
| [`examples/exemple_bas_niveau.py`](examples/exemple_bas_niveau.py) | API des classes (télescope, ciel, FTS, détecteur) |

Documentation : [`docs/tools.md`](docs/tools.md), [`docs/ephemeris.md`](docs/ephemeris.md).

## Installation

Python ≥ 3.10 avec `numpy scipy astropy matplotlib h5py pyyaml pytest` et **ORB** (env orb3). ORB est la seule
source des données d'instrument (voir « Données d'instrument : ORB ») : l'ETC n'en garde aucune copie.
Installation en mode éditable, pour importer `etc` de n'importe où (études, notebooks) :

```bash
cd ~/Astro/Python/etc
pip install -e . --no-deps         # dans orb3 (les dépendances y sont déjà)
python -m pytest -q tests          # aucun échec attendu (les écarts connus sont en xfail)
python examples/exemple_simulation.py
```

## Point d'entrée : `Simulation`

`etc.simulation.Simulation` est le point d'entrée de l'ETC. Elle lit un fichier d'entrée YAML (télescope, ciel,
cible, instrument, mode, détecteur, observation) en unités implicites (h, nm, arcsec, m², erg/s/cm²/arcsec²,
km/s), et tout paramètre peut être changé à la volée par un kwarg.

```python
from etc.simulation import Simulation

sim = Simulation("thesee")             # préréglage, chemin d'un .yaml ou dict
spec = sim.run()                       # spectre réel (avec bruit), un etc.spectrum.Spectrum
sim.plot()                             # interférogramme et spectre, avec et sans bruit, SNR attendu par raie
sim.summary()                          # temps, cadence, SNR par raie
sim.snr                                # {"Halpha": 67.2, "[OIII]5007": 44.1, …}

Simulation("thesee", exposure_h=5, detector="em", halpha=3e-16).run()
Simulation("sitelle", filter="SN2", target="planetary_nebula", oiii=1e-14, R=1000)
sim.set(sky="omm_zenith", seed=1).run()                # modifie la même simulation
```

**Préréglages** (`etc/data/simulation/`, `list_presets()`) :

| nom | instrument |
|---|---|
| `thesee` | OMM, SN2+SN3 (vrai filtre double), continu ×4, Nüvü en comptage, R(Hα)=3500, ciel « OMM référence » |
| `thesee_stepscan` | même instrument en step-scan SN3 (ordre 8), CCD 100 kHz, 10,49 s par pas |
| `thesee_cmos` | THÉSÉE avec une CMOS (Marana : 1,6 e⁻, 0,3 e⁻/px/s, pixel 0,305″) en step-scan replié (ordre le plus haut que la bande permet), filtre étroit 646,5–686,2 nm, une lecture et 5 s de frais par pas |
| `sitelle` | CFHT, SN3 (courbes ORB), step-scan, 4,1 s par pas, CCD |
| `lvm` | spectrographe IFU à fibres (LVM, Paranal, 16 cm) : 3 canaux R = 2700/4000/4600, fibres de 35,3″, poses de 900 s |

Un fichier YAML perso peut hériter d'un préréglage avec `base: thesee` et ne donner que ce qui change.

**Continu de la cible** : `target__continuum_ab=21.5` (μ AB/arcsec², plat en f_ν, atténué par l'atmosphère) ajoute le continu de la cible (galaxie, synchrotron) au bruit du multiplex, sans l'ajouter au signal des raies. `null` par défaut.

**Surcharges** : `exposure_h=5` (clé unique dans tout le fichier), `detector__gain=1000` ou
`**{"detector.gain": 1000}` (clé ambiguë), `instrument={"R": 5000}` (section entière). Raccourcis : `target="…"`
(type de cible), `detector="pc|em|ccd"`, `sky="omm_reference|omm_zenith|maunakea_dark|paranal_dark"`,
`filter="SN1|SN2|SN3|SN23"` ou `filter=[645, 685]` (créneau en nm). Une clé inconnue lève `KeyError`.

**Mode spectrographe** (`instrument.kind: spectrograph`, préréglage `lvm`) : même interface (`run`, `snr`, `summary`,
`plot`), mais un spectrographe à résolution constante en Å au lieu du FTS. Clés de `instrument` :
`R_channels: [[λmin_nm, λmax_nm, R], …]` (un spectrographe par canal, R à λ du centre du canal ; recouvrements coupés
au milieu) ou `R` (un seul canal, R à `R_ref_nm`, centre de bande par défaut) ; `fiber_arcsec` (fibre ronde, carré
de même surface) ou la taille d'élément habituelle ; `sky_fibers` (n fibres de ciel : ajoute la variance du ciel
soustrait / n). Côté `mode` : `min_exposure_s` (poses de cette durée, T arrondi au-dessus ; avertissement si
T < min) ou `n_exposures`. `fit_orb()` n'existe qu'en FTS. Validation : à 2973 s sur NGC 891 (niches du plan),
`Simulation("lvm")` donne SNR 4,95 sur [S II]6716+6731 là où l'ancien calcul de `compare_niches_v2` donnait 5
(`tests/test_simulation_spectro.py`).

```python
Simulation("lvm", exposure_h=1, halpha=1e-17).run()
Simulation("thesee", instrument={"kind": "spectrograph", "R": 5000})   # IFU dans la bande de THÉSÉE
```

**Données d'instrument : ORB.** ORB est le cœur commun d'ORBS, ORCS, Oort et l'ETC, et la seule source des
données d'instrument : l'ETC lit tout dans `orb/data` par `etc.orb_data`. La clé `orb` du YAML choisit la
configuration d'instrument d'ORB (`orb/data/config.<orb>.orb` : `thesee`, `sitelle`, `spiomm`) :

- `telescope.area_m2: orb` : surface collectrice `MIR_SURFACE` (OMM : 15 217 cm², d'après le manuel de l'OMM de
  1997 : ouverture utile 157,5 cm, baffle central 73,7 cm ; CFHT : 81 700 cm²) ;
- `sky.extinction: orb` : courbe `ATM_EXTINCTION_FILE` (MEGANTIC : 0,22 / 0,15 mag/masse d'air au bleu / rouge de
  580 nm, modèle de référence du plan ; MAUNA_KEA pour SITELLE) ; `[k_rouge, k_bleu]` reste possible ;
- `instrument.filter: SN23` (et `filter_file: null`) : filtre d'ORB `filter_<nom>.hdf5` ;
- `detector.camera: hnu1024` : fichier caméra d'ORB `camera.<nom>.txt` (partagé avec Oort) pour les valeurs non
  données dans le YAML (obscurité, CIC, bruits de lecture, cadence max, η du comptage, par modèle alpha/gamma/omega).

**Throughput** : le throughput n'est plus un scalaire. C'est le produit des courbes de `instrument.curves`, du
filtre et du scalaire `instrument.throughput` (1 par défaut). L'EM est appliquée une seule fois, à part. Chaque courbe
est un nombre, une courbe d'ORB (`orb:FICHIER`, ou `orb:CLÉ` pour le fichier nommé par une clé de la configuration
d'ORB, `^2` pour un carré) ou un csv « lambda_nm,value » (chemin relatif à `etc/data/`). Pour THÉSÉE :
télescope `orb:MIR_TRANSMISSION_FILE^2` (2 miroirs : un miroir du CFHT au carré, comme `orb.photometry`, ≈ 0,82 à Hα ;
identique à ±0,5 % à l'aluminium nu de Rakić 1995), optique `orb:OPTICS_FILE` (SpIOMM mesurée, Rochon 2006, annexe 3 :
`SPIOMM.optics.hdf5`), QE `orb:SPIOMM.cam1.QE.hdf5` (CCD de SpIOMM, provisoire en attendant la QE de la Nüvü).
L'EM est le scalaire `instrument.modulation_efficiency` multiplié par les courbes de `instrument.me_curves` (mêmes
formats) ; pour THÉSÉE, la 4RT de la séparatrice de SpIOMM `orb:4RT_FILE` (Rochon 2006, annexe 3, RT4). Autres
courbes d'ORB : `SPIOMM.optics_nodip.hdf5` (optique sans le creux à 740 nm propre à SpIOMM) et
`SPIOMM.ME_alignment.hdf5` (EM(λ) de SpIOMM due au désalignement, Airy ajustée à 0,70 à 632,8 nm, annexe 4, à
utiliser avec `modulation_efficiency=1.0`). `sim.modulation_efficiency(λ_nm)` renvoie l'EM(λ).
`sim.plot_throughput()` trace chaque courbe et le total ; `sim.throughput_curves()` les renvoie. Changer une
courbe : `Simulation("thesee", curves={"qe": "chemin.csv"})` (les autres courbes restent) ; `curves=None` les retire
toutes. Pour SITELLE (`transmission: orb`), tout le modèle photométrique d'ORB est repris (`etc.sitelle`, identique à
`orb.photometry.Photometry` à 1e-5 près, voir `tests/test_orb_data.py`).

**Résultats** : `sim.results` contient `spectrum`, `spectrum_model` (sans bruit), `interferogram`,
`interferogram_noisy`, `scene`, `snr`, `frames` (cadence, λ_PC), `timing` (pas, pose, frais, durée totale) et
`warnings`. Le SNR est la borne de Fisher (`line_snr_fit`) pour les raies où le filtre transmet.

### Vers ORB et ORCS : `convert_to_orb()`

Tout `Spectrum` et tout `Interferogram` ont une méthode `convert_to_orb()`. Pour un spectre issu de `Simulation`,
ORB recalcule le spectre à partir de l'interférogramme simulé (`orb.fft.RealInterferogram` →
`RealSpectrum`, mêmes paramètres step/order/zpd_index), ce qui donne un objet prêt pour `fit()`. Pour un autre
spectre, on obtient un `orb.core.Cm1Vector1d` sur un axe régulier en cm⁻¹.

```python
orb_spec = spec.convert_to_orb()                       # orb.fft.RealSpectrum
fit = sim.fit_orb()                                    # raccourci : fit sincgauss des raies de la cible
fit = orb_spec.fit(["Halpha", "[NII]6583"], fmodel="sincgauss", pos_def="1", pos_cov=0,
                   sigma_def="1", sigma_cov=20)
```

ORB doit être importable (`conda activate orb3`). Conventions d'ORB à connaître :

- l'erreur d'ORB vaut √2 × le bruit de l'ETC (ORB ne prend pas le facteur ½ de la partie réelle) ;
- les flux d'ORB sont en unités « longueur d'onde » (∝ 1/σ²) : les rapports bleu/rouge ne sont pas ceux des pics ;
- utiliser `fmodel="sincgauss"` : les raies simulées ont σ = 20 km/s, un `sinc` pur donne χ²ᵣ ≈ 5.

Validé : le spectre d'ORB est identique au spectre de l'ETC, et le SNR du flux Hα ajusté par ORB sur 8 tirages
(SITELLE 217, step-scan 66, continu EM 44) suit la borne de Fisher de l'ETC (213, 91, 53) à la statistique près.

## Exemple bas niveau

Région HII (Hα = 1e-15 erg/s/cm²/arcsec²) vue par THÉSÉE en balayage continu, comptage de photons, filtre SN3 :

```python
import astropy.units as u
from etc.sky import preset
from etc.emission import EmissionLineSpectrum
from etc.telescope import Telescope
from etc.detector import Detector
from etc.fts import ScanningInterferometer
from etc.snr import line_snr_fit

band = (6465 * u.AA, 6862 * u.AA)
ciel = preset("paranal", "dark", crop=band)                 # erg/s/cm²/Å/arcsec²
sb = 1e-15 * u.erg / u.s / u.cm**2 / u.arcsec**2
scene = ciel + EmissionLineSpectrum.hii_region(ciel.wavelength, sb)
tel = Telescope.from_orb("thesee")                     # OMM 1,6 m : MIR_SURFACE d'ORB (15 217 cm²)

fts = ScanningInterferometer(
    throughput=0.35, modulation_efficiency=0.90, R_halpha=3500, bandwidth=band,
    pixel_size=0.75 * u.arcsec, binning=4,                # élément 3″ = 4×4 px
    detector=Detector.hnu1024("alpha", gain=5000, photon_counting=True),
    cameras=2, zpd_fraction=0.2, oversample=4,
    order=0, scan_mode="continuous", scan_oversampling=4,
    frame_policy="optimal", fps_max=16.7)

T = 3 * u.h
obs = fts.observe(scene, tel, T)                          # spectre attendu, bruit dans obs.meta["noise"]
gab = fts.observe(EmissionLineSpectrum.from_lines(ciel.wavelength, [(6562.8 * u.AA, sb)]), tel, T)
print(line_snr_fit(obs, [gab], [fts.fwhm_at(6562.8 * u.AA)]))   # ≈ 107
print(obs.meta["frames"])                                 # cadence, images/échantillon, λ_PC
```

Cet exemple est aussi dans `examples/exemple_bas_niveau.py` : `python examples/exemple_bas_niveau.py`.

Le principe est toujours le même : une **scène** (`Spectrum` en brillance de surface), un **télescope**, un
**instrument** avec son **détecteur**, puis `observe()`. Le SNR d'une raie se mesure avec `line_snr_fit` en
donnant comme gabarit la raie seule, observée avec le même instrument.

## API

### Spectres : `etc.spectrum`, `etc.emission`, `etc.sky`

| Objet | Rôle |
|---|---|
| `Spectrum(wavelength, flux, native_fwhm=None, meta={})` | Spectre 1D. `+` entre spectres de même grille ; `crop`, `rebin_to_grid`, `sample`, `to_photons`, `to_wavenumber`, `convolve_constant_fwhm`, `plot`. `_clone(flux=…)` pour une copie modifiée. |
| `EmissionLineSpectrum.from_lines(λ, [(λ0, flux_intégré), …], sigma_velocity=20 km/s)` | Raies gaussiennes, flux en erg/s/cm²/arcsec². Gabarits prêts : `hii_region`, `planetary_nebula`, `supernova_remnant`, `agn_nlr`. |
| `SkySpectrum.dark()`, `.grey()` | ESO SkyCalc Paranal (masse d'air 1). `components["airglow_lines"]` sépare les raies OH du continu ; `to_energy_flux()`. |
| `sky.preset(nom, moon=None, crop=None)`, `sky.build(base, continuum_scale, lines_scale, crop)` | Ciel prêt à l'emploi (erg/s/cm²/Å/arcsec²). `sky.PRESETS` est la seule table de ciels, partagée avec `Simulation(sky=nom)` : `omm_reference`, `omm_zenith`, `maunakea_dark`, `paranal_dark` (continu rouge/bleu, raies OH inchangées) et `paranal`, `mauna_kea`, `calar_alto`, `omm` (décalage gris, hypothèses ; `meta["hypothese_ciel"]`). **Attention :** `"omm"` = Paranal ×2,51 partout (−1 mag), raies OH comprises. Ce n'est pas le ciel « OMM référence » du plan. |
| `common.crop_to_bandwidth(spec, (λmin, λmax))` | Coupe un spectre à une bande. |
| `sitelle.transmission(filtre, λ)`, `apply_transmission(spec, t)`, `modulation_efficiency(λ)`, `atmosphere(λ, X)` | Courbes réelles de SITELLE lues dans ORB. `apply_transmission` sert aussi pour n'importe quelle courbe t(λ), par exemple le vrai filtre SN2+SN3 de THÉSÉE. Options `include_atmosphere`, `include_telescope`, `cameras` ; `plot=True` (+ `include_me=True`, `ax=`) trace chaque courbe et le total et renvoie un dict {nom: courbe, "total": t}, pratique dans Jupyter. |

### Télescope et détecteurs : `etc.telescope`, `etc.detector`

| Objet | Rôle |
|---|---|
| `Telescope(collecting_area, throughput=1)` | Surface collectrice. La transmission de l'instrument se met dans l'instrument. |
| `Detector(bias_noise, dark_current, cic, frame_time, emccd_gain, photon_counting, pc_efficiency=0.91)` | Modèle commun. CCD : `emccd_gain=None`, var = signal + fond + n·RN². EMCCD : F² = 2, `bias_noise` = bruit **en sortie** (divisé par le gain). Comptage : var = N(e^λ − 1), sans RN ni F². `frame_time=None` = une lecture par pose ou par pas. |
| `Detector.hnu1024(model="alpha"/"gamma", gain, photon_counting, fps)` | Nüvü HNü 1024 (fiche) : 16,7 im/s plein cadre, CIC 0,0015, obscurité selon le modèle. |
| `Detector.ccd(read_noise, dark)`, `Detector.emccd(mode, model)`, `Detector.qcmos()` | Préréglages rapides (CCD 3,5 e⁻ ; HNü 1024 en `"em"` ou `"pc"` ; qCMOS 0,27 e⁻, à vérifier). |
| `detector.FramedEMCCD.hnu1024(mode, fps, cic, dark, eta, pixels_per_element)` | EMCCD trame par trame du plan v5 (trames non entières, fond non multiplié par η, pixels natifs par élément ; CIC 0,002, obscurité 4e-4) ; `pc_efficiency(x, …)`, `coincidence_factor(m)`. |
| `fts.ChipBinnedDetector.from_detector(det, n²)` | Binning sur la puce : une lecture et un CIC par super-pixel. On l'obtient aussi avec `binning_mode="chip"` dans `ScanningInterferometer`. |

### Instruments : `etc.fts`, `etc.spectrograph`

`ScanningInterferometer` (dans `fts`, hérite d'`Interferometer`) est la classe à utiliser pour un FTS :

| Paramètre | Sens |
|---|---|
| `throughput`, `modulation_efficiency` ou `me_curve` | Transmission globale (QE comprise) et EM ; `me_curve` = EM(λ) (callable ou `(λ_nm, EM)`). |
| `R_halpha`, `bandwidth`, `order`, `step` | R = λ/FWHM du sinc à Hα. L'ordre et le pas sont déduits de la bande, sauf si on les impose (SITELLE SN3 : ordre 8, 2943 nm). `fts.r_halpha_for(R, λ_ref)` convertit une résolution donnée à une autre longueur d'onde. |
| `pixel_size`, `binning`, `binning_mode` | Pixel de l'élément et binning n×n, `"software"` (défaut) ou `"chip"`. |
| `zpd_fraction`, `nyquist_margin` | Part de l'interférogramme avant le ZPD (0,2 dans le plan). |
| `scan_mode`, `scan_oversampling` | `"step_scan"` ou `"continuous"`. En continu, chaque échantillon intègre une plage d'OPD de la taille du pas (modulation × sinc(σΔ)). Le suréchantillonnage réduit ce mélange. |
| `oversample` | Suréchantillonnage de la grille spectrale de synthèse (4 dans le plan). |
| `cameras` | 2 = les deux sorties lues (tout le flux). |
| `frame_policy`, `fps_max`, `pc_lambda_max` | `"detector"` (cadence du détecteur), `"per_step"` (une image par pas ou échantillon), `"optimal"` (cadence minimale avec ≤ `pc_lambda_max` e⁻/px/image en comptage, plafonnée à `fps_max`). Un avertissement est émis si la cadence demandée dépasse `fps_max` ou si λ_PC dépasse `pc_lambda_max`. |
| `overhead_per_step`, `overhead_per_cube` | Frais. **Ils ne sont pas retirés de la pose** : `observe(T)` répartit T sur les pas, et `cube_overheads()` donne les frais à part. Pour un temps d'horloge fixe, passer T − n_pas × overhead. |

Méthodes : `n_steps`, `sampling` (ordre, pas, n, ZPD), `fwhm_at(λ)`, `exposure_per_step(T)`,
`detected_spectrum(scene, tel, T)` (e⁻ détectés par bin), `make_interferogram(...)` (`Interferogram`),
`observe(scene, tel, T, noise=False)` (spectre reconstruit en e⁻ par bin, `meta["noise"]` et `meta["frames"]`),
`plan(T)` et `scan_report(T)` (récapitulatif de l'échantillonnage). `fts.resolution_table(ins, {nom: λ})`
donne R pour chaque raie.

`Interferogram` (`etc.interferogram`) : `from_spectrum(...)`, `with_noise_model(det, t_pas, n_pixels)`,
`add_noise(...)`, `get_spectrum(mertz=True)` (méthode d'ORB : −moyenne, rampe de Mertz, FFT), `plot`.
`fts_sampling(σmin, σmax, opd_max, …)` choisit l'ordre et le pas.

`Spectrograph` (`etc.spectrograph`) : même `observe()` pour un IFU à résolution constante en Å.

### SNR : `etc.snr`

| Fonction | Usage |
|---|---|
| `line_snr_fit(obs, [gabarits], [fwhm], half_window_fwhm=8, background=True, combine="sum")` | **Méthode du plan.** Ajustement linéaire pondéré de profils connus (borne de Fisher). `combine="sum"` donne le SNR du flux total, par exemple le doublet [S II]. |
| `joint_line_fit(...)`, `fisher_covariance(...)` | Ajustement conjoint de type ORCS (amplitudes, vitesse, largeur). |
| `line_snr`, `line_snr_diff`, `compare_snr` | Mesures par fenêtres (anciennes). |
| `monte_carlo_snr(ins, scene, tel, T, λ0, n=200)` | Contrôle empirique (5 à 15 % sous Fisher en FTS). |

### Planification de mission : `etc.tools`

Trois outils à défauts complets depuis le seul nom de l'instrument (« thesee » : OMM, ciel OMM, HNü 1024 en comptage,
balayage continu, SN23, élément de 1,43″), surchargeables par mot-clé comme `Simulation`. Doc :
[`docs/tools.md`](docs/tools.md) ; notebook : [`examples/tools.ipynb`](examples/tools.ipynb).

```python
from etc import tools
sim = tools.get_cube_params("thesee", 3500, "SN23", 3, npass=2)   # paramètres du servo + Simulation prête
tools.compare_targets(sim)                                         # SNR pour plusieurs types de région
tools.get_target_ephemeris("omm", "26/11/30", "NGC7635")           # masse d'air (nuit, mois "26/11", année, plage)
tools.get_targets_list("omm", "26/11/30")                          # cibles > 1', X < 1,5, taille et brillance
```

### Observabilité et plan d'observation : `etc.ephemeris`

Module autonome, sans `Simulation`, documenté à part dans [`docs/ephemeris.md`](docs/ephemeris.md), avec un
notebook prêt à l'emploi : [`examples/ephemeris.ipynb`](examples/ephemeris.ipynb). Le site par défaut est l'OMM ;
on peut prendre `Site.maunakea()`, `Site.paranal()`, `Site.at(lat, lon, alt)` ou `Site.from_name(...)`. Les cibles
se donnent par nom, par coordonnées ou par `SkyCoord`.

```python
from etc.ephemeris import Ephemeris, Site, MoonConstraint, plot_night, plot_airmass_night
eph = Ephemeris(year=2027)                                   # OMM
eph.plan(["M31", "NGC 891", ("W4", "2h45m +61d")], t_block=3 * u.h, moon=MoonConstraint())
eph.visibility("NGC 891").plot_map()
plot_night(["M31", "M33"], "2027-10-15", site=Site.maunakea())
plot_airmass_night(["M1", "M31"], "2027-10-15", max_airmass=1.3)       # masse d'air pendant une nuit
eph.plot_airmass_year(["M1", "M31"], max_airmass=1.3)                  # masse d'air sur l'année
eph.airmass_table(["M1", "M31"], max_airmass=1.3)                      # masse d'air moyenne, cible × mois
```

## Pièges connus

- **Frais step-scan :** `observe(T)` ne retire pas `overhead_per_step`. Pour un temps d'horloge fixe, il faut passer
  T − n × overhead.
- **Mélange d'OPD en continu :** l'atténuation vaut sinc(σΔ). Il faut vérifier `scan_oversampling` et la cadence
  (`obs.meta["frames"]["cadence_hz"]` ≤ 16,7 im/s ; un avertissement est émis sinon).
- **Filtre double en step-scan :** à l'ordre 8 (pas d'environ 2825 nm), la bande SN2 se replie sur la bande SN3
  ([O III]4959 tombe sur Hα, Hβ près de [S II]6731). L'ETC ne modélise que le bruit de ce flux, pas ces raies
  fantômes.
- **Ciel :** pour comparer au plan de recherche, il faut prendre le ciel « OMM référence » (v5), et non
  `sky.preset("omm")`.
- **Comptage de photons :** il faut garder λ ≤ 0,1 e⁻/px/image (`pc_lambda_max`). Sinon, réduire le flux par pixel
  ou utiliser une ROI pour monter la cadence.

## Études

Les études qui utilisent l'ETC sont hors du dépôt :

- plan de recherche (niches, concept C1, figure 1 de la candidature, anciennes comparaisons FTS vs spectrographe
  `comparaisons/`) : `~/Astro/Poste ULaval/code_etc/` (voir son README) ;
- simulations de THÉSÉE (notebook `test_etc.ipynb`, documents SpIOMM et OMM) : `~/Astro/Instrumentation/THÉSÉE/simulations/` et `docs/`.
