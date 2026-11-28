# Vérification et amélioration de l'ETC, puis comparatif révisé (branche `etc-verif`)

**État au 2026-11-27 : A, B et C sont faits. Rien n'est commité.**

- **Tests :** `python -m pytest tests/test_verif_etc.py -q` (env `optics` : pytest 9.1.1, astropy 8.0.3) donne **38 réussis, 4 `xfail`, 1 ignoré**.
  - Un `xfail` est un écart connu, documenté par un test qui échouera volontairement le jour où l'écart sera corrigé.
  - Le test ignoré est celui de Dragonfly (A11), non testable faute de conditions publiées.
- **Suite existante :** 4 échecs antérieurs à ce travail (`test_filter`, `test_interf` ×2, `test_spectro`), non touchés.
- **Comparatif révisé :** `python niches/compare_niches_v2.py` (environ 2 min 40 s) écrit ses sorties dans `niches/v2/`.
- **Changements dans `etc/` :** de nouveaux modules et de nouvelles fonctions seulement. **Aucun comportement par défaut existant n'a changé.** La seule fonction ajoutée à un module existant est `etc/snr.py` : `line_snr_fit`, `fisher_covariance`, `joint_line_fit`.

| Nouveau fichier | Contenu |
|---|---|
| `etc/fts_modes.py` | `ScanningInterferometer` : suréchantillonnage (A2), pas imposé (B3), une ou deux sorties (B6), cadence EMCCD (A6, A7, B4), EM(λ) (B7), binning sur la puce (A7), frais (B10). Aussi `r_halpha_for`, `resolution_table` (B2), `optimal_frame_time` (B4). |
| `etc/sitelle.py`, `etc/data/sitelle/*.csv` | Courbes réelles de SITELLE importées d'ORB. |
| `etc/skies.py` | Ciels prédéfinis (B5). |
| `etc/detectors.py` | Bibliothèque de détecteurs (B8). |
| `scripts/import_orb_curves.py` | Import des courbes d'ORB (env `orb3`, h5py). |
| `niches/config/*.yaml` | Configuration du comparatif (B9). |
| `niches/compare_niches_v2.py`, `niches/verif_plots.py` | Comparatif révisé ; figures et tableaux A3/A4. |

## Résumé

| Point | Résultat | Effet sur le comparatif |
|---|---|---|
| A1 Bilan de photons, deux sorties | **OK** | — |
| A2 Forme de raie, échantillonnage | **Écart, corrigé** (option `oversample`) | FTS jusqu'à ×2 plus rapides selon la position des raies |
| A3 Raies résolues | **OK** | Le SNR baisse quand R monte (choix de R = 3500 justifié) |
| A4 R(λ) à Δσ constant | **OK** | — |
| A5 Step-scan SITELLE | **OK** sur le pas, l'ordre et la forme ; **écarts** de convention (corrigés par configuration) et de **normalisation CFHT** (×1,30 en SNR, ouvert) | Les frais par pas dominent SITELLE à 35″ |
| A6 Balayage continu | **OK** ; **écart** de cadence EMCCD, corrigé par option (B4) | Mode amplifié 7 à 36 % plus rapide |
| A7 Modèle EMCCD | **OK** ; binning sur la puce et une image par pas ajoutés en option | — |
| A8 Ciel | **OK** pour les raies OH ; **écart** : ciel en longueurs d'onde du vide, raies dans l'air ; masse d'air non paramétrable | Faible |
| A9 Multibande | **OK** ; [NII]6548 et [OIII]4959 ajoutés ; bords en créneau | Bruit multiplex un peu plus grand |
| A10 Mesure des raies | **OK** ; conjoint ≈ Fisher en multiraie ; [SII] séparé coûte jusqu'à ×3 | Variantes `joint` et `sii_sep` |
| A11 Compétiteurs | LVM : **écart** (notre modèle ~2,2 fois trop lent, ouvert) ; Dragonfly : non testable | Le rapport compact/LVM peut être surestimé jusqu'à ×2,2 en faveur du compact |
| A12 Frais par pointé | **OK**, visibles dans le CSV | — |

---

## A. Vérifications

### A1. Bilan de photons et deux sorties : OK

- **Transmission :** elle s'applique une fois au flux total (rapport 1,0000).
- **Bruit :** la somme des variances des pas vaut N_tot, donc le bruit est √(N1+N2).
- **Modulation :** sur une raie monochromatique, max/moyenne = 2 et min = 0. L'ETC est donc exactement la combinaison I1 − I2.
- **SNR analytique :** pour une raie non résolue centrée sur un bin, interférogramme unilatéral, SNR = L/√(2 N_tot) à 3 % près.
- **Tests :** `test_a1_*`.
- **Ouvert :** avec 20 à 30 % du côté négatif du ZPD, le bruit par bin descend à 1,2 N_tot et le SNR d'une raie centrée monte de 4 à 8 %. Ce cas n'a pas de valeur théorique de référence dans l'énoncé.

### A2. Forme de raie et échantillonnage : écart, corrigé par option

- **Écart :** `Interferogram.from_spectrum` ramène le spectre d'entrée sur la grille des bins de sortie. Une raie à mi-bin devient deux demi-raies : Σp²/L² = 0,50, SNR ×0,71.
- **Correction :** `ScanningInterferometer(oversample=4)` synthétise l'interférogramme sur une grille 4 fois plus fine. Σp²/L² = 1,00 ± 0,01 pour toute position (de 0 à 0,9 bin). Avec `oversample=1` (défaut), le comportement d'origine est inchangé.
- **Utilisation :** le comparatif v2 utilise `oversample = 4`.
- **Tests :** `test_a2_sum_p2_independent_of_position` (`xfail`, comportement par défaut) et `test_a2_fixed_with_oversample`.

### A3. Raies résolues : OK

- **Enveloppe de cohérence :** pour une raie gaussienne de σ = 20 km/s, l'enveloppe de l'interférogramme suit exp(−2π²σ_σ²x²) à 3 % près, entre 20 et 80 % de la MPD (`test_a3_coherence_envelope`).
- **SNR en fonction de R** (`niches/v2/a3_snr_vs_R.png`). Hα à 3e-17 erg/s/cm²/arcsec², 1 h, 3″, 1 m², η = 0,35, détecteur idéal :

  | R(Hα) | 1000 | 2000 | 3500 | 5000 | 10 000 |
  |---|---|---|---|---|---|
  | SNR Fisher, σ = 20 km/s | 4,0 | 3,9 | 3,6 | 3,3 | 2,3 |
  | SNR Fisher, σ = 50 km/s | 3,8 | 3,2 | 2,5 | 2,1 | 1,3 |
  | σ_v (ajustement conjoint), σ = 20 km/s | 51 km/s | 18 km/s | 12 km/s | 10 km/s | 11 km/s |

  En FTS, le bruit de photons se répartit sur tous les canaux. Une raie résolue perd donc du SNR quand R monte, alors que la précision sur la vitesse plafonne vers R ≈ 5000 pour 20 km/s. **R = 3500 est un bon compromis.**

### A4. R(λ) à Δσ constant : OK

Dans un cube, R(λ) = R(Hα)·λ_Hα/λ (`test_a4_resolution_scales_as_one_over_lambda`). Les R par raie sont dans le CSV du comparatif (colonne `R_par_raie`). Pour un cube multibande à R(Hα) = 3500 :

| [OII]3727 | Hβ | [OIII]5007 | Hα | [NII]6583 | [SII]6716 | [SII]6731 |
|---|---|---|---|---|---|---|
| 6163 | 4725 | 4588 | 3500 | 3489 | 3420 | 3413 |

### A5. Step-scan de SITELLE

**Pas et ordre : OK.** Avec l'ordre maximal, la formule ORBS (éq. 25–27) est reproduite : SN3 n = 17, δx = 5,823 µm. À SNR photonique, le temps de pose ne dépend pas du nombre de pas. Le bruit de lecture croît comme n_pas × σ_lect². Tests `test_a5_*`.

**Conventions retenues (décisions du 2026-11-27) :**
- **R :** donné à Hα, il fixe la MPD avec R = λ/FWHM du sinc, comme l'ETC et l'ETC du CFHT. La formule MPD = R/(2σ) donnerait 1,2067 fois moins de pas.
- **Ordres et pas imposés :** SN1 ordre 8 (1647 nm), SN2 ordre 6 (1680 nm), SN3 ordre 8 (2943 nm), avec **20 % du côté négatif du ZPD** pour tous les FTS.
- **Écart corrigé en route :** avec le pas mécanique, la bande SN3 se replie (647 à 654 nm hors de l'ordre 8). Le pas OPD effectif vaut pas × cos(15,35°), l'angle hors axe au centre du champ (ORB `config.sitelle.orb`). Avec ce pas, aucun repliement (`test_b3_sitelle_imposed_step`).
- **Résultat :** SN3 à R = 3500 donne **612 pas** ; SN2 à R = 1000 au centre de la bande donne 233 pas.

**ETC du CFHT.**
- **Configuration :** le formulaire et ses fichiers (`param_Sitelle.txt`, `SN*_param.txt`) donnent les ordres 8/6/8, 20 % de ZPD, **4,1 s de frais par pas** (3,25 s est l'ancienne valeur), un bruit de lecture de 4,5 e⁻ et 842 pas pour SN3 à R = 5000. L'ETC retrouve ces 842 pas à 6 % près.
- **Calcul en ligne :** le serveur renvoie une erreur HTTP 500 à chaque soumission, donc aucune valeur de SNR n'en sort.

**Validation contre les courbes précalculées** de la page SITELLE_etc.php (HII, Hα = 1e-13, 5 s par pas) :
- **Forme : OK.** La loi SNR² ∝ R est reproduite : le rapport ETC/CFHT, corrigé de A2, est constant à moins de 1 % de R = 600 à 1800.
- **Normalisation : écart, ouvert.**
  - Avec une transmission plate de 0,40 et EM = 1, l'ETC donne un SNR 1,51 fois plus grand.
  - Avec les **courbes réelles de SITELLE** (ci-dessous), l'écart tombe à **1,30**, soit 1,7 fois moins de temps.
  - L'ETC du CFHT compte bien les deux sorties (confirmé), ce n'est donc pas la cause.
  - **Pistes, non vérifiées :** gabarit HII du CFHT (continu nébulaire, raies plus fortes dans SN3), définition de leur « SNR du continu », ε = 1,05, ancienne configuration ayant servi aux courbes précalculées.
  - **Tests :** `test_a5_cfht_curve_shape*` passent ; `test_a5_cfht_curve_normalisation` est en `xfail`.

**Courbes réelles de SITELLE** (`etc/sitelle.py`, importées d'ORB, commit local f8d3a96 du 2026-04-08).
- **Modèle :** t(λ) = t_atm · R_miroir² · t_optique · t_filtre · QE moyenne des deux caméras, et EM(λ) = 4RT · EM_jitter(16 nm)² · EM_front d'onde(λ/30).
- **Validation :** la **table 2 de Martin et al. (2021)** est reproduite à 0,01 près, terme par terme, pour SN1, SN2 et SN3 (`test_sitelle_curves_reproduce_table2`).
- **Remarque sur la table 2 :** la ligne « t » vaut t × EM, et non t seul comme l'écrit l'éq. 13.
- **Remarque sur ORB :** `MEGANTIC.atm_ext.hdf5` est identique à `MAUNA_KEA.atm_ext.hdf5`.

**Frais par pas.** À 3,5 s/pas, SITELLE CCD (SN2 + SN3, 845 pas) cumule 2958 s de frais par pointé, soit 2746 s à 3,25 s/pas et 3211 s à 3,8 s/pas (±8 %). À 35″ et pour les grandes cibles, **les frais par pas dominent SITELLE.**

### A6. Balayage continu (THÉSÉE, compact)

- **Échantillonnage : OK.** La MPD est la même que celle de SITELLE à R(Hα) égal. Le Nyquist est respecté sur toute l'étendue multibande. Aucun frais par image : seuls comptent le retour du miroir (30 s, hypothèse) et le laser.
- **Ordre :** ordre 0 en balayage continu (décision). Le cube [OII]–[SII] de M33 fait 7148 échantillons à R = 3500. Le nombre d'images par cube et la cadence sont dans le CSV v2 (`n_pas`, `images_par_cube`, `cadence_hz`).
- **Écart de cadence :** `Detector.hnu1024` lit à 16,7 im/s quel que soit l'échantillonnage, ce qui pénalise le mode amplifié de 7 à 36 %.
  - **Correction (B4) :** `frame_policy='optimal'`, qui prend une image par échantillon en mode amplifié, et en comptage de photons autant d'images qu'il faut pour rester sous 0,1 e⁻/pixel/image.
  - **Balayage le plus rapide possible :** n_échantillons / 16,7 im/s, soit 428 s pour THÉSÉE. La pose est relevée à ce minimum quand il le faut (signalé dans `notes`).
- **Écart mineur, non corrigé :** `_n_frames` n'a pas de tolérance d'arrondi, donc `fps = 1/t` donne 2 images au lieu de 1 (`xfail`). `ScanningInterferometer` le contourne.

Tableau du point d'étape (premier comparatif, R = 5000, ordre maximal, une image par échantillon) :


| Niche | Instrument | Élément | Ordre | Échantillons (= images/cube) | Pose T | Cadence 1 image/éch. | Images ETC/éch. (16,7 im/s) | e⁻/pixel/éch. |
|---|---|---|---|---|---|---|---|---|
| cygnus | THÉSÉE 12′ | 3″ | 2 | 2830 | 3,4 h | 0,234 Hz | 72 | 7,19 |
| cygnus | THÉSÉE 12′ | 35″ | 2 | 2830 | 87 s | 32,6 Hz | 1 | 0,0457 |
| cygnus | Compact B | 3″ | 2 | 2830 | 43,9 h | 0,0179 Hz | 933 | 60,1 |
| cygnus | Compact B | 35″ | 2 | 2830 | 1144 s | 2,47 Hz | 7 | 0,546 |
| w4w5 | THÉSÉE 12′ | 3″ | 2 | 2830 | 3,6 h | 0,218 Hz | 77 | 8,13 |
| w4w5 | THÉSÉE 12′ | 35″ | 2 | 2830 | 93 s | 30,5 Hz | 1 | 0,0516 |
| w4w5 | Compact B | 3″ | 2 | 2830 | 30,4 h | 0,0258 Hz | 647 | 44,1 |
| w4w5 | Compact B | 35″ | 2 | 2830 | 794 s | 3,57 Hz | 5 | 0,401 |
| n6888 | THÉSÉE 12′ | 3″ | 2 | 2863 | 1,2 h | 0,658 Hz | 26 | 2,08 |
| n6888 | THÉSÉE 12′ | 35″ | 2 | 2863 | 33 s | 86,6 Hz | 1 | 0,014 |
| n6888 | Compact B | 3″ | 2 | 2863 | 15,8 h | 0,0502 Hz | 333 | 17,5 |
| n6888 | Compact B | 35″ | 2 | 2863 | 412 s | 6,95 Hz | 3 | 0,159 |
| m33 | THÉSÉE 12′ | 3″ | 1 | 5601 | 17,3 h | 0,09 Hz | 186 | 14,7 |
| m33 | THÉSÉE 12′ | 35″ | 1 | 5601 | 449 s | 12,5 Hz | 2 | 0,0942 |
| m33 | Compact B | 3″ | 1 | 5601 | 147,1 h | 0,0106 Hz | 1580 | 80,4 |
| m33 | Compact B | 35″ | 1 | 5601 | 1,1 h | 1,47 Hz | 12 | 0,729 |
| n891 | THÉSÉE 12′ | 3″ | 31 | 191 | 61,9 h | 1/1,17e+03 s | 19490 | 813 |
| n891 | THÉSÉE 12′ | 35″ | 31 | 191 | 1614 s | 0,118 Hz | 142 | 5,22 |
| n891 | Compact B | 3″ | 31 | 191 | 535,3 h | 1/1,01e+04 s | 168487 | 4,51e+03 |
| n891 | Compact B | 35″ | 31 | 191 | 3,8 h | 0,0138 Hz | 1207 | 40,5 |
| virgo | THÉSÉE 12′ | 3″ | 110 | 56 | 197,0 h | 1/1,27e+04 s | 211494 | 5,89e+03 |
| virgo | THÉSÉE 12′ | 35″ | 110 | 56 | 1,4 h | 0,0109 Hz | 1537 | 37,9 |
| virgo | Compact B | 3″ | 110 | 56 | 1723,9 h | 1/1,11e+05 s | 1850718 | 3,3e+04 |
| virgo | Compact B | 35″ | 110 | 56 | 12,3 h | 1/788 s | 13167 | 295 |


### A7. Modèle EMCCD : OK, options ajoutées

- **Mode amplifié :** var = 2(signal + fond) + n_pix·n_img·(σ_lect/G)².
- **Comptage de photons :** efficacité 0,91 et pertes par coïncidence, var = N(e^λ − 1).
- **CIC et obscurité :** comptés par image et par pixel (`test_a7_emccd_models`).
- **Binning :** **logiciel** par défaut (lecture et CIC par pixel). Le binning **sur la puce** est une nouvelle option (`binning_mode='chip'` : une lecture et un CIC par superpixel). L'hypothèse « un CIC par superpixel » est optimiste (`test_a7_chip_vs_software_binning`).
- **SITELLE + EMCCD :** une image par pas en mode amplifié (`frame_policy='per_step'`, `test_a7_one_frame_per_step`). En comptage de photons, une image par pas est impossible (λ ≫ 0,1), on prend donc plusieurs images par pas sous 0,1 e⁻/pixel/image.

### A8. Ciel

- **Raies OH : OK.** Le ciel ESO SkyCalc sombre de Paranal (grille de 0,024 Å) traite les raies OH une par une (`test_a8_oh_lines_resolved`).
- **Lune :** paramétrable via les fichiers `dark` et `grey`.
- **Écart 1 :** les longueurs d'onde de SkyCalc sont **dans le vide**, celles des raies nébulaires de l'ETC **dans l'air** (1,8 Å d'écart à Hα). Effet faible sur le SNR, mais la coïncidence des raies avec les raies OH est décalée.
- **Écart corrigé le 2026-11-28 :** dans `etc/sky.py`, les noms `airglow_lines` et `airglow_continuum` étaient inversés par rapport aux colonnes SkyCalc (`flux_ael` = raies). Test `test_a8_airglow_component_names`.
- **Écart 2 :** la **masse d'air n'est pas paramétrable**, car les fichiers sont à masse d'air 1. Il faudrait d'autres fichiers SkyCalc (ouvert).

### A9. Multibande

- **Masquage : OK.** La scène est nulle hors des bandes étroites.
- **Raies compagnes :** **[NII]6548 (= [NII]6583/2,95) et [OIII]4959 (= [OIII]5007/2,98)** sont maintenant dans la scène du comparatif v2 (`test_a9_masking_and_companions`).
- **Bords :** en créneau pour THÉSÉE et le compact, faute de courbe de filtre multibande réelle (ouvert). SITELLE utilise ses vrais filtres (courbes ORB).

### A10. Mesure des raies

- **Ajustement de type ORCS (B1) :** `etc.snr.joint_line_fit`, avec vitesse et dispersion **communes** à toutes les raies du cube et des amplitudes libres. Le SNR vient de la matrice de Fisher.
- **Raie seule :** le SNR conjoint vaut 0,72 fois celui de Fisher à profil connu, car l'amplitude est corrélée à la largeur (`test_a10_joint_fit_vs_fisher`).
- **Multiraie (comparatif v2) :** conjoint et Fisher donnent des temps à 10 % près, puisque la vitesse et la largeur sont contraintes par toutes les raies.
- **[SII] :** la somme est plus facile que chaque raie séparément (`test_a10_sii_sum_vs_separate`). En séparé, les temps augmentent jusqu'à ×3 quand [SII] limite (W4/W5, M33, NGC 891).

### A11. Compétiteurs

- **LVM :** R réel par canal (Drory et al. 2024, sec. IV.4 : 2700 en b, 4000 en r, 4600 en z), bruit de soustraction du ciel (variance × (1 + 1/59 fibres de ciel)), poses d'au moins 900 s.
  - **Validation : écart, ouvert.** Pour 6e-18 erg/s/cm²/arcsec² en Hα en 900 s, notre modèle donne SNR = 3,3 au lieu de 5 (`xfail`). Notre LVM est donc **environ 2,2 fois trop lent**.
  - **Source :** valeur lue dans un résumé des sec. V.1 et table 1 de Drory et al. ; le texte complet n'a pas été lu en entier, valeur à confirmer.
  - **Causes probables :** bruit de lecture supposé (3 e⁻ × √12 par bin), transmission de 25 % supposée.
- **Dragonfly :** la limite d'environ 1e-20 erg/s/cm²/arcsec² (Chen et al. 2024, arXiv:2406.15101, sec. 1) n'a ni niveau de SNR, ni échelle spatiale, ni temps de pose. Elle n'est **pas testable** (test ignoré).
  - **Différence avec l'énoncé :** l'article donne 60 lentilles Hα et 32 [OIII] (l'énoncé : 40 par raie).
  - **Hors bande :** des filtres de 30 nm, repris dans le modèle réaliste.

### A12. Frais par pointé : OK

Ils sont comptés de la même façon pour tous les instruments et visibles dans le CSV (`frais_pointe_s`, `frais_detail`) :
- **Pointage et acquisition :** 120 s, pour tous les instruments.
- **Laser de calibration :** 2 × 60 s par cube FTS.
- **SITELLE :** pas × 3,5 s.
- **Balayage continu :** retour du miroir, 30 s.
- **Dragonfly :** 300 s par filtre.
- **Étoiles standard :** par nuit, non comptées par pointé.

---

## B. Améliorations de l'ETC

| | Fait | Où | Test |
|---|---|---|---|
| B1 | Ajustement conjoint (vitesse et dispersion communes), SNR par raie, σ_v, σ_σ | `etc.snr.joint_line_fit`, `fisher_covariance` | `test_a10_*` |
| B2 | R donné à une longueur d'onde de référence, tableau de R par raie | `fts_modes.r_halpha_for`, `resolution_table` | `test_a4_*` |
| B3 | Step-scan : ordre, pas imposé, nombre de pas, frais par pas, EMCCD à une image par pas | `ScanningInterferometer(step, order, overhead_per_step, frame_policy)` | `test_b3_*`, `test_a7_one_frame_per_step` |
| B4 | Optimiseur de cadence (≥ 1 image par échantillon, ≤ 0,1 e⁻/pixel/image en comptage) | `fts_modes.optimal_frame_time`, `frame_policy='optimal'` | `test_b4_*` |
| B5 | Ciels Paranal, Mauna Kea, Calar Alto, OMM (+1 mag, hypothèse signalée) | `etc.skies` | `test_b5_*` |
| B6 | Une ou deux sorties | `ScanningInterferometer(cameras=1/2)` | `test_b6_one_output` (SNR × 1/√2) |
| B7 | EM(λ) en vecteur | `ScanningInterferometer(me_curve=...)`, `etc.sitelle.modulation_efficiency` | `test_b7_*` |
| B8 | Bibliothèque de détecteurs : CCD, EMCCD amplifié ou comptage, qCMOS | `etc.detectors` | `test_b8_*` |
| B9 | Configuration YAML par niche et par instrument ; tests de non-régression (A1–A3, forme CFHT) | `niches/config/*.yaml` | `test_b_default_*`, `test_a1_*`, `test_a3_*`, `test_a5_cfht_*` |
| B10 | Sorties détaillées : pose et frais séparés, raie limitante, R par raie, pas, images, cadence, durée calendaire | `niches/v2/niches_v2.csv` | — |

**Hypothèses de B à valider :**
- **Ciels :** Mauna Kea = Paranal ; Calar Alto = Paranal − 0,4 mag.
- **qCMOS :** valeurs de fiche ORCA-Quest (0,27 e⁻, 0,006 e⁻/s, 5 im/s), à vérifier.

---

## C. Comparatif révisé

**Configuration** (`niches/config/`) :
- **Mesure :** ajustement de Fisher, `oversample = 4`.
- **SNR ≥ 5 :** sur les raies fortes seulement ; [OII] pour M33 seulement.
- **Résolution :** THÉSÉE et compact à R = 3500 en Hα, ordre 0. SITELLE : SN3 à R = 3500, SN1 et SN2 à R = 1000.
- **ZPD :** 20 % du côté négatif.
- **Multiplex :** [NII]6548 et [OIII]4959 inclus.
- **Transmission de SITELLE :** courbes ORB (sans atmosphère, deux caméras).
- **LVM et Dragonfly :** comme décrits en A11 ; Dragonfly réaliste (filtres de 0,8 nm + 2λv/c, hors bande de 30 nm de même durée pour M33, NGC 891 et Virgo).

**Variantes :**
- **`ref` :** Paranal, Fisher.
- **`sii_sep` :** [SII] mesuré raie par raie.
- **`joint` :** ajustement conjoint (B1).
- **`omm` :** ciel de l'OMM pour **tous** les instruments.
- **`rouge` :** Hα, [NII] et [SII] seulement, niches 1, 2, 3, 5 et 6.

**Sorties** (`niches/v2/`) :
- `niches_v2.csv` (725 lignes) ;
- `niches_v2_<variante>.png/.pdf` (5 figures) ;
- `rapports_v2.csv` ;
- `a3_snr_vs_R.png`.

**Rapports de temps total** (meilleur F² de chaque instrument ; < 1 signifie que le compact 4×B est plus rapide) :

| Niche | 3″ : compact 4×B / SITELLE CCD | 35″ : compact 4×B / SITELLE CCD | 35″ : compact 4×B / LVM |
|---|---|---|---|
| 1. Cygnus Loop | 0,50 | 0,010 | 0,17 |
| 2. W4/W5 | 0,34 | 0,008 | 0,14 |
| 3. NGC 6888 | 0,94 | 0,025 | 0,17 |
| 4. M33 | 0,56 | 0,022 | 0,54 |
| 5. NGC 891 | **1,76** | 0,25 | 0,68 |
| 6. Virgo | 0,39 | 0,14 | 0,25 |

**Plage des rapports par variante :**

| Variante | 3″ : compact 4×B / SITELLE | 35″ : compact 4×B / LVM |
|---|---|---|
| `ref` | 0,34 – 1,76 | 0,14 – 0,68 |
| `sii_sep` | 0,39 – 1,89 | 0,17 – 0,90 |
| `joint` | 0,32 – 1,75 | 0,13 – 0,71 |
| `omm` | 0,38 – 1,82 | 0,19 – **1,15** |
| `rouge` | 0,06 – 1,76 | 0,10 – 0,68 |

**Lecture :**
1. **Face à LVM (dispersif) à 35″ :** le compact 4×B est plus rapide dans les 6 niches en `ref`. Mais notre modèle LVM est probablement ~2,2 fois trop lent (A11). Une fois corrigé, le compact resterait plus rapide pour Cygnus, W4/W5, NGC 6888 et Virgo (rapports 0,3 à 0,55). M33 (1,2) et NGC 891 (1,5) passeraient du côté de LVM. Le compact apporte en plus R = 3500 à 6000, contre 2700 à 4600, et peut descendre à 3″.
2. **Face à SITELLE :** à 35″, le compact 4×B est 4 à 120 fois plus rapide. SITELLE y est dominé par les frais par pas (845 pas × 3,5 s par pointé) et par le nombre de pointés. À 3″, le compact 4×B est 1,1 à 3 fois plus rapide, **sauf pour NGC 891** (SITELLE 1,8 fois plus rapide, [SII] limitant).
3. **[SII] mesuré raie par raie** réduit l'avantage du compact sur les niches où [SII] limite.
4. **La variante `rouge`** favorise beaucoup le compact : il évite Hβ, [OIII] et [OII], et ses bandes, donc son bruit multiplex, sont plus étroites.
5. **Sous le ciel de l'OMM**, appliqué à tous, le compact perd le plus : petite ouverture, donc plus limité par le ciel. Le rapport avec LVM monte jusqu'à 1,15 (M33).
6. **Dragonfly réaliste** reste le plus rapide à 3″ dans toutes les niches (de 0,7 à 93 h, contre 2,7 à 236 h pour le compact 4×B). À 35″, le compact 4×B le bat dans 5 niches sur 6 (Virgo exceptée). Dragonfly ne donne ni vitesse ni largeur.

## Ce qui reste ouvert

1. **Normalisation CFHT (A5) :** écart de ×1,30 en SNR avec les courbes ORB. Il faudrait des valeurs de l'ETC du CFHT une fois le serveur rétabli, ou son gabarit HII.
2. **LVM (A11) :** confirmer la profondeur de 6e-18 dans le texte complet de Drory et al., puis caler la transmission et le bruit de lecture.
3. **Ciel (A8) :** passer le ciel dans l'air (ou les raies dans le vide) ; fichiers SkyCalc à d'autres masses d'air ; mesure du ciel de l'OMM.
4. **Bords réels** d'un filtre multibande pour THÉSÉE et le compact (A9).
5. **Hypothèses à confirmer :**
   - frais par pas de SITELLE + EMCCD (1,5 s) ;
   - retour du miroir (30 s) ;
   - laser (2 × 60 s) ;
   - deux sorties lues pour THÉSÉE et le compact ;
   - CIC par superpixel en binning sur la puce ;
   - qCMOS ;
   - Calar Alto et Mauna Kea.
6. **Suite existante :** 4 échecs antérieurs à ce travail.
