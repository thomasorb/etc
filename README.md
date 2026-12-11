# ETC spectro / FTS (THÉSÉE, SITELLE, SpIOMM)

Calculateur de temps de pose pour spectro-imageurs à transformée de Fourier (step-scan et balayage continu) et
spectrographes IFU. Toutes les grandeurs portent des unités `astropy`. Le paquet `etc/` est la bibliothèque. Les
études (niches du plan de recherche, cas réels THÉSÉE, comparatif de caméras) sont des scripts dans `niches/`.

```
etc/                    bibliothèque (point d'entrée : simulation.py, voir « Simulation »)
  data/simulation/      préréglages YAML de Simulation (thesee, thesee_stepscan, sitelle)
  data/                 ciels SkyCalc (sky/dark.fits, grey.fits), courbes SITELLE d'ORB, bibliothèque stellaire
niches/
  compare_niches_v2.py  pipeline des niches : scènes, critères SNR ≥ 5, résolution du temps, figures
  config/               instruments.yaml (SITELLE, THÉSÉE thesee12, LVM…), niches.yaml, run.yaml
  c1/                   plan de recherche (run_c1_v2…v5), cas réels THÉSÉE, comparatif de caméras
tests/                  pytest (test_verif_etc.py = vérification complète, test_cadence.py, test_binning.py…)
scripts/                import des courbes ORB, bibliothèque stellaire
run_cases.py, cases.py, make_figure.py, make_table.py   figure 1 de la candidature (voir la fin)
```

## Installation

Python ≥ 3.10 avec `numpy scipy astropy matplotlib h5py pyyaml pytest` (ORB en plus pour `convert_to_orb`). Rien à installer : on lance tout depuis la
racine du dépôt (les scripts de `niches/` ajoutent eux-mêmes la racine à `sys.path`).

```bash
cd ~/Astro/Python/etc
python -m pytest -q tests          # quelques échecs connus listés dans niches/VERIF_ETC.md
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
| `sitelle` | CFHT, SN3 (courbes ORB), step-scan, 4,1 s par pas, CCD |

Un fichier YAML perso peut hériter d'un préréglage avec `base: thesee` et ne donner que ce qui change.

**Surcharges** : `exposure_h=5` (clé unique dans tout le fichier), `detector__gain=1000` ou
`**{"detector.gain": 1000}` (clé ambiguë), `instrument={"R": 5000}` (section entière). Raccourcis : `target="…"`
(type de cible), `detector="pc|em|ccd"`, `sky="omm_reference|omm_zenith|maunakea_dark|paranal_dark"`,
`filter="SN1|SN2|SN3|SN23"` ou `filter=[645, 685]` (créneau en nm). Une clé inconnue lève `KeyError`.

**Throughput** : le throughput n'est plus un scalaire. C'est le produit des courbes de `instrument.curves`, du
filtre et du scalaire `instrument.throughput` (1 par défaut). L'EM est appliquée une seule fois, à part. Chaque courbe
est un nombre ou un csv « lambda_nm,value » (chemin relatif à `etc/data/`). Pour THÉSÉE (`etc/data/thesee/`) :
optique de SpIOMM mesurée (Rochon 2006, annexe 3), QE du CCD de SpIOMM (provisoire, en attendant la Nüvü),
télescope OMM `telescope_omm_cfht2.csv` (2 miroirs approximés par la courbe d'un miroir du CFHT au carré,
comme ORB le fait pour SpIOMM, ≈ 0,82 à Hα ; aucune mesure de l'OMM trouvée, provisoire). Surface collectrice de l'OMM :
1,5884 m² = π·0,8² × (1 − 0,21), obscuration centrale de 21 % (manuel OMM 1997, p. 1-1). L'EM est le scalaire `instrument.modulation_efficiency` multiplié par
les courbes de `instrument.me_curves` (mêmes formats) ; pour THÉSÉE, la 4RT de la séparatrice de SpIOMM (Rochon 2006,
annexe 3, RT4). Autres courbes disponibles dans `etc/data/thesee/` : `optics_spiomm_sans_creux.csv` (optique sans le
creux à 740 nm propre à SpIOMM) et `em_alignement_spiomm.csv` (EM(λ) de SpIOMM due au désalignement, Airy ajustée à
0,70 à 632,8 nm, annexe 4, à utiliser avec `modulation_efficiency=1.0`). `sim.modulation_efficiency(λ_nm)` renvoie
l'EM(λ). `sim.plot_throughput()` trace chaque courbe et le total ;
`sim.throughput_curves()` les renvoie. Changer une courbe : `Simulation("thesee", curves={"qe": "chemin.csv"})` (les
autres courbes restent) ; `curves=None` les retire toutes.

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
from etc.skies import sky
from etc.emission import EmissionLineSpectrum
from etc.telescope import Telescope
from etc.detector import Detector
from etc.fts_modes import ScanningInterferometer
from etc.snr import line_snr_fit

band = (6465 * u.AA, 6862 * u.AA)
ciel = sky("paranal", "dark", crop=band)                 # erg/s/cm²/Å/arcsec²
sb = 1e-15 * u.erg / u.s / u.cm**2 / u.arcsec**2
scene = ciel + EmissionLineSpectrum.hii_region(ciel.wavelength, sb)
tel = Telescope(collecting_area=1.5884 * u.m**2)       # OMM 1,6 m, obscuration 21 % (manuel OMM 1997)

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

Cet exemple est aussi dans `scripts/exemple_api.py` : `python scripts/exemple_api.py`.

Le principe est toujours le même : une **scène** (`Spectrum` en brillance de surface), un **télescope**, un
**instrument** avec son **détecteur**, puis `observe()`. Le SNR d'une raie se mesure avec `line_snr_fit` en
donnant comme gabarit la raie seule, observée avec le même instrument.

## API

### Spectres : `etc.spectrum`, `etc.emission`, `etc.sky`, `etc.skies`, `etc.stellar`

| Objet | Rôle |
|---|---|
| `Spectrum(wavelength, flux, native_fwhm=None, meta={})` | Spectre 1D. `+` entre spectres de même grille ; `crop`, `rebin_to_grid`, `sample`, `to_photons`, `to_wavenumber`, `convolve_constant_fwhm`, `degrade_to_fwhm`, `plot`. `_clone(flux=…)` pour une copie modifiée. |
| `EmissionLineSpectrum.from_lines(λ, [(λ0, flux_intégré), …], sigma_velocity=20 km/s)` | Raies gaussiennes, flux en erg/s/cm²/arcsec². Gabarits prêts : `hii_region`, `planetary_nebula`, `supernova_remnant`, `agn_nlr`. |
| `SkySpectrum.dark()`, `.grey()`, `.bright()` | ESO SkyCalc Paranal (masse d'air 1). `components["airglow_lines"]` sépare les raies OH du continu ; `to_energy_flux()`. |
| `skies.sky(site, moon, crop)` | Ciel prêt à l'emploi. **Attention :** `site="omm"` = Paranal ×2,51 partout (−1 mag), raies OH comprises et sans extinction. Ce n'est pas le ciel « OMM référence » du plan de recherche (voir plus bas). |
| `StellarSpectrum.old_population()`, `.young_population()`… | Continus stellaires (FSPS) ; `scale_to_surface_brightness`, `scale_to_abmag`… |
| `common.crop_to_bandwidth(spec, (λmin, λmax))` | Coupe un spectre à une bande. |
| `filter.Filter(center, width, edge, peak_transmission)` | Filtre trapézoïdal analytique ; `apply`, `crop`. |
| `sitelle.transmission(filtre, λ)`, `apply_transmission(spec, t)`, `modulation_efficiency(λ)`, `atmosphere(λ, X)` | Courbes réelles de SITELLE importées d'ORB. `apply_transmission` sert aussi pour n'importe quelle courbe t(λ), par exemple le vrai filtre SN2+SN3 de THÉSÉE. Options `include_atmosphere`, `include_telescope`, `cameras` ; `plot=True` (+ `include_me=True`, `ax=`) trace chaque courbe et le total et renvoie un dict {nom: courbe, "total": t}, pratique dans Jupyter. |

### Télescope et détecteurs : `etc.telescope`, `etc.detector`, `etc.emccd`, `etc.detectors`, `etc.fts_modes`

| Objet | Rôle |
|---|---|
| `Telescope(collecting_area, throughput=1)` | Surface collectrice. La transmission de l'instrument se met dans l'instrument. |
| `Detector(bias_noise, dark_current, cic, frame_time, emccd_gain, photon_counting, pc_efficiency=0.91)` | Modèle commun. CCD : `emccd_gain=None`, var = signal + fond + n·RN². EMCCD : F² = 2, `bias_noise` = bruit **en sortie** (divisé par le gain). Comptage : var = N(e^λ − 1), sans RN ni F². `frame_time=None` = une lecture par pose ou par pas. |
| `Detector.hnu1024(model="alpha"/"gamma", gain, photon_counting, fps)` | Nüvü HNü 1024 (fiche) : 16,7 im/s plein cadre, CIC 0,0015, obscurité selon le modèle. |
| `emccd.FramedEMCCD.hnu1024(mode, fps, cic, dark, eta, pixels_per_element)` | Variante du plan v5 (CIC 0,002, obscurité 4e-4) ; `pc_efficiency(x, …)`, `coincidence_factor(m)`. |
| `detectors.ccd()`, `emccd(mode)`, `qcmos()`, `make(nom)` | Bibliothèque rapide. |
| `fts_modes.ChipBinnedDetector.from_detector(det, n²)` | Binning sur la puce : une lecture et un CIC par super-pixel. On l'obtient aussi avec `binning_mode="chip"` dans `ScanningInterferometer`. |

### Instruments : `etc.interferometer`, `etc.fts_modes`, `etc.spectrograph`

`ScanningInterferometer` (dans `fts_modes`, hérite d'`Interferometer`) est la classe à utiliser pour un FTS :

| Paramètre | Sens |
|---|---|
| `throughput`, `modulation_efficiency` ou `me_curve` | Transmission globale (QE comprise) et EM ; `me_curve` = EM(λ) (callable ou `(λ_nm, EM)`). |
| `R_halpha`, `bandwidth`, `order`, `step` | R = λ/FWHM du sinc à Hα. L'ordre et le pas sont déduits de la bande, sauf si on les impose (SITELLE SN3 : ordre 8, 2943 nm). `fts_modes.r_halpha_for(R, λ_ref)` convertit une résolution donnée à une autre longueur d'onde. |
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
`plan(T)` et `scan_report(T)` (récapitulatif de l'échantillonnage). `fts_modes.resolution_table(ins, {nom: λ})`
donne R pour chaque raie.

`Interferogram` (`etc.interferogram`) : `from_spectrum(...)`, `with_noise_model(det, t_pas, n_pixels)`,
`add_noise(...)`, `get_spectrum(mertz=True)` (méthode d'ORB : −moyenne, rampe de Mertz, FFT), `apodize`, `plot`.
`fts_sampling(σmin, σmax, opd_max, …)` choisit l'ordre et le pas.

`Spectrograph` (`etc.spectrograph`) : même `observe()` pour un IFU à résolution constante en Å.

### SNR : `etc.snr`

| Fonction | Usage |
|---|---|
| `line_snr_fit(obs, [gabarits], [fwhm], half_window_fwhm=8, background=True, combine="sum")` | **Méthode du plan.** Ajustement linéaire pondéré de profils connus (borne de Fisher). `combine="sum"` donne le SNR du flux total, par exemple le doublet [S II]. |
| `joint_line_fit(...)`, `fisher_covariance(...)` | Ajustement conjoint de type ORCS (amplitudes, vitesse, largeur). |
| `line_snr`, `line_snr_diff`, `compare_snr` | Mesures par fenêtres (anciennes). |
| `monte_carlo_snr(ins, scene, tel, T, λ0, n=200)` | Contrôle empirique (5 à 15 % sous Fisher en FTS). |

### Observabilité : `etc.ephemeris`

`Site.omm()`, `Ephemeris(site, year, step)`, puis `.visibility(coord, min_alt, moon=MoonConstraint(...))` donne un
objet `Visibility` avec les méthodes `t_vis_max()`, `n_nights(t_cube)`, `hours_per_year()`, `monthly()`, `season()`
et `best_window_airmass(t_cube)`.

## Études dans `niches/`

### Pipeline des niches (`niches/compare_niches_v2.py`, importé comme `cv`)

| Fonction | Rôle |
|---|---|
| `Scene(niche, ciel)` | Scène complète et composantes raie par raie (`.full`, `.comp`, `.sky`). |
| `requirements(niche, variante)` | Raies à amener à SNR 5. |
| `fts_cubes(spec, niche, variante, scène)` | Cubes à observer pour un instrument décrit dans `config/instruments.yaml`. **Attention :** pour THÉSÉE (`kind: continuous`), la scène est masquée à des fenêtres idéales autour des groupes de raies (environ 6 nm + 4 nm). |
| `solve_time(f, t0)` | Résout T pour SNR = 5. `f(T)` doit renvoyer un tuple dont le premier élément est le SNR. |
| `element_pixels(3.0, pix)` | Binning n et pixel effectif pour l'élément de 3″. |
| `n_pointings(surface, champ)` | Nombre de champs. |

Les versions successives du plan de recherche sont `c1/run_c1_v2.py` à `run_c1_v5.py`. Chacune écrit ses sorties
dans `c1/vN/`, et le rapport d'écarts dans `ECARTS_C1.md`. La v5 est la référence actuelle : ciel « OMM
référence » et `FramedEMCCD`.

Conventions du plan, reprises par les scripts THÉSÉE : élément de 3″, SNR ≥ 5, pointage de 120 s et laser de 120 s
par cube, THÉSÉE à 280 h/an, SITELLE au CFHT à 160 h/an. Le ciel « OMM référence » est construit par
`run_c1_v5.sky_for("OMM référence", "red"/"blue")` : Paranal sombre, raies OH inchangées, continu ×1,41 dans le
rouge et ×1,6 dans le bleu, extinction k = 0,15 / 0,22 à X = 1,3.

### Cas réels THÉSÉE (`niches/c1/run_thesee_reel.py`)

```bash
python niches/c1/run_thesee_reel.py [--quick]
```

Ce script calcule 9 configurations sur toutes les niches : Nüvü alpha et gamma en continu EMCCD, en continu
comptage, en continu CCD classique, et en step-scan CCD classique (frais par pas = max(10,49 s de lecture à
100 kHz, 5 s de stabilisation)), plus SITELLE au CFHT. Il utilise le vrai filtre double
`~/Astro/Instrumentation/THÉSÉE/filter_SN23.hdf5` (la variable `THESEE_FILTER` permet de le remplacer). La sortie
`c1/reel/thesee_reel_detail.csv` donne, par cube : t_pointé, frais, nombre de pas, temps de trame, cadence, flux
moyen (e⁻/s/px/caméra) et e⁻/px/trame. Fonctions réutilisables : `thesee_instrument(cam, mode, scan, bande)`,
`thesee_cube(cam, mode, scan, niche)`, `sitelle_cube(niche)`, `observed_omm(niche)`, `omm_sky_full()`,
`filter_curve(λ)`.

### Comparatif de caméras (`niches/c1/run_cameras_thesee.py`)

```bash
python niches/c1/run_cameras_thesee.py --check     # 1 cas par mode (Nüvü, W4/W5) : test de l'API
python niches/c1/run_cameras_thesee.py --legacy    # doit retrouver run_thesee_reel.py (13,47 / 22,10 / 8,95 h)
python niches/c1/run_cameras_thesee.py --quick     # W4/W5, toutes les caméras (10 à 20 min)
python niches/c1/run_cameras_thesee.py             # complet
#   --cams nuvu_hnu1024,andor_ikonl936   --scen sep,dbl,nsep,nmulti   --cic-par 0.5
```

- **Catalogue** : `c1/cameras_thesee.yaml`. Une entrée par caméra : `kind` (emccd, ccd ou cmos), format, `px_um`,
  `dark`, `cic`, `qe` (table), `em` (vitesse du registre, décalage vertical, `fps_cap`), `conv` (vitesses et bruit
  de lecture), `cmos` (bruit de lecture, temps de lecture). Les fiches marquées `verif: true` sont à vérifier.
- **Modèle de super-pixel** : `c1/camera_model.py`, sans dépendance à l'ETC, testé par `tests/test_binning.py`.
  - `load_catalog()` charge le catalogue.
  - `pixel_arcsec(cam)` donne le pixel natif (27,7″/mm, donc 0,36″ pour 13 µm).
  - `field_arcmin(cam)` donne le champ, borné à 12′ (6,15′ pour la HNü 1024).
  - `superpixel(cam, mode, n, vitesse, cic_par_frac)` donne le bruit de lecture, l'obscurité, le CIC et le temps
    de lecture du binning n×n : charges sommées sur la puce pour un CCD ou un EMCCD, somme numérique (n·RN) pour un
    CMOS. `cic_par_frac` est la part parallèle du CIC.
  - `configurations(cam)` énumère toutes les combinaisons (balayage, super-pixel) permises.
- **Scénarios de filtre** : `sep` (SN3 et SN2 séparés), `dbl` (SN2+SN3, un seul cube continu), `nsep` (filtres
  étroits rouge et vert séparés), `nmulti` (un filtre étroit multibande). Les bandes étroites couvrent chaque
  groupe de raies ± (v + 0,5 nm). Le scénario `best` prend le meilleur filtre pour chaque cible.
- **Fonctions** :
  - `cube_time(cam, sp, scan, niche, scen)` donne le temps d'un cube.
  - `best_per_target(rows)` retient la meilleure configuration par caméra, scénario et cible. Pour les filtres à
    un seul cube, c'est le même réglage pour le rouge et le vert, avec le plus long des deux temps ; sinon, la somme
    des deux cubes.
  - `report`, `figure` et `write_csv` produisent les sorties.
- **Sorties** dans `c1/cameras/` : `cameras_detail.csv`, `comparatif_cameras_thesee.csv`, la figure, `REPORT.md`
  et `erreurs.log`, qui liste les configurations refusées par l'ETC.

## Pièges connus

- **Frais step-scan :** `observe(T)` ne retire pas `overhead_per_step`. Pour un temps d'horloge fixe, il faut passer
  T − n × overhead.
- **Mélange d'OPD en continu :** l'atténuation vaut sinc(σΔ). Il faut vérifier `scan_oversampling` et la cadence
  (`obs.meta["frames"]["cadence_hz"]` ≤ 16,7 im/s ; un avertissement est émis sinon).
- **Filtre double en step-scan :** à l'ordre 8 (pas d'environ 2825 nm), la bande SN2 se replie sur la bande SN3
  ([O III]4959 tombe sur Hα, Hβ près de [S II]6731). L'ETC ne modélise que le bruit de ce flux, pas ces raies
  fantômes.
- **Ciel :** pour comparer au plan de recherche, il faut prendre le ciel « OMM référence » (v5), et non
  `skies.sky("omm")`.
- **Comptage de photons :** il faut garder λ ≤ 0,1 e⁻/px/image (`pc_lambda_max`). Sinon, réduire le flux par pixel
  ou utiliser une ROI pour monter la cadence.

## Figure 1 de la candidature (programme iFTS)

Depuis la racine du dépôt :

    python -m figure_candidature.run_cases    # ETC -> rho_cases.csv (~15 s)
    python -m figure_candidature.make_figure  # figure1.{svg,pdf,png}
    python -m figure_candidature.make_table   # tableau_cas.{csv,tex}

- `cases.py` : cas scientifiques (Q1–Q3 du 3 pages + Crabe), iFTS, scénarios de débit.
- `instruments_reference.csv` : paramètres des instruments et leurs sources.
- `legendes.tex` : `\legendeLongue` (dossiers) et `\legendeCourte` (3 pages).

rho = SNR_iFTS / SNR_IFU à même télescope, même pose, même élément, même R.
Région de la figure : (F·rho^a, r/rho^(1-a)), 0 ≤ a ≤ 1, de rho_min à rho_max.
