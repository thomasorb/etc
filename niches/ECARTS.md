# Niches : ETC vs modèle simple

Fichiers (dans `niches/`, tous régénérés par `python niches/compare_niches.py`, ~20 s, env `gaia`, astropy 8.0.2) :

- `niches_etc.csv` : niche, instrument, élément, F², pose par pointé, pointés, cubes, temps total, durée calendaire, raie limitante.
- `niches_etc.png` / `.pdf` : la figure.
- `ecarts_etc_simple.csv` : rapport ETC / simple, total et **pose seule** (frais retirés ; ils sont identiques dans les deux modèles).
- `modele_niches_simple.py` (ton fichier, sortie redirigée vers `res_simple.json`).

L'ETC (`etc/`) n'a pas été modifié.

**Deux mesures du SNR de raie** (option `--snr`) :

```bash
python niches/compare_niches.py                    # fenêtre ±1,5 FWHM (convention de l'ETC, snr.py)
python niches/compare_niches.py --snr ajustement   # ajustement du profil -> fichiers *_ajust.*
```

L'ajustement est fait dans `compare_niches.py`, pas dans l'ETC. C'est un ajustement linéaire pondéré du profil instrumental de chaque raie (sinc pour les FTS, gaussienne pour LVM), avec un fond constant, sur ±8 FWHM. Le profil de chaque raie vient de l'ETC lui-même : on observe la raie seule. Le SNR est tiré de la matrice de covariance (borne de Fisher). Profil, ciel et position de la raie sont supposés connus : c'est la borne optimiste. Pour [SII], les deux composantes sont ajustées librement et le SNR porte sur leur somme.

## Fenêtre ou ajustement : résumé

| | Fenêtre (ETC) | Ajustement |
|---|---|---|
| ETC / simple, pose seule, FTS multibande | ×4,6 à ×12 | ×2,9 à ×5,4 |
| ETC / simple, pose seule, SITELLE | ×1,9 à ×10 | ×1,0 à ×4,1 |
| ETC / simple, LVM (total) | ×1 à ×3,5 | ×1 à ×1,8 |
| Gain de l'ajustement sur la pose | — | ×1,5 à ×2,5 (THÉSÉE, compact), ×1,8 à ×3,1 (SITELLE), ×1 à ×2,2 (LVM) |

Même avec l'ajustement, un FTS reste environ 3 à 5 fois plus lent que le modèle simple. En photons purs, le facteur par rapport à L/√N_tot vaut 3,4 à 4,9 pour une raie seule et 7,5 à 8,7 pour [SII]. Ce facteur résiduel combine deux effets :

- **×2 :** le bruit d'un bin spectral d'un interférogramme unilatéral est √(2 N_tot).
- **×1,6 à ×2,2 :** la raie s'étale sur 2 ou 3 bins. Il y a environ 1,2 bin par FWHM, avec la largeur intrinsèque de 20 km/s et la phase de la raie par rapport aux bins. Seule une fraction Σp²/L² = 0,46 à 0,63 du flux est « utile » dans l'ajustement.

Instrument le plus rapide avec l'ajustement, **hors Dragonfly équivalent** (meilleur des deux F²) :

| Niche | 3″ | 35″ |
|---|---|---|
| 1. Cygnus Loop | SITELLE + EMCCD 243 h (CCD : 277 h) | compact 4×B 3,3 h |
| 2. W4/W5 | compact 4×B 99 h | compact 4×B 1,0 h |
| 3. NGC 6888 | SITELLE + EMCCD 0,7 h | compact 4×B 0,05 h |
| 4. M33 | compact 4×B 147 h | compact 4×B 1,2 h (LVM : 1,4 h) |
| 5. NGC 891 | SITELLE CCD 87 h | LVM 0,9 h (SITELLE + EMCCD : 1,0 h) |
| 6. Virgo | compact 4×B 431 h | compact 4×B 3,1 h |

Par rapport à la fenêtre, deux places changent : Cygnus à 3″ (SITELLE + EMCCD passe devant SITELLE CCD) et M33 à 35″ (le compact 4×B passe devant LVM).

La suite de ce document décrit le mode **fenêtre**.

## Dragonfly équivalent : un filtre par raie

Comme demandé, on suppose maintenant que Dragonfly dispose d'un filtre de 0,8 nm pour chaque raie requise. Les 40 objectifs observent un filtre à la fois, et les poses des filtres s'additionnent, avec 300 s de frais par filtre et par pointé. Ce Dragonfly couvre donc les 6 niches.

**Résultat : à SNR égal sur le flux des raies, ce Dragonfly est le plus rapide presque partout**, y compris face au compact 4×B. La seule exception est NGC 6888 à 35″ : compact 4×B 0,05 h, LVM 0,28 h, Dragonfly 0,36 h.

| Niche | 3″ : meilleur FTS (ajust.) | 3″ : Dragonfly | 35″ : meilleur FTS (ajust.) | 35″ : LVM | 35″ : Dragonfly |
|---|---|---|---|---|---|
| 1. Cygnus Loop | 243 h | 4,7 h | 3,3 h | 13 h | 2,3 h |
| 2. W4/W5 | 99 h | 1,6 h | 1,0 h | 5,4 h | 0,9 h |
| 3. NGC 6888 | 0,7 h | 0,6 h | 0,05 h | 0,28 h | 0,36 h |
| 4. M33 | 147 h | 2,6 h | 1,2 h | 1,4 h | 0,6 h |
| 5. NGC 891 | 87 h | 6,2 h | 1,0 h | 0,9 h | 0,4 h |
| 6. Virgo | 431 h | 26 h | 3,1 h | 7,0 h | 0,5 h |

Cet avantage tient à l'étendue de Dragonfly, pas au bruit. Il a 40 × 0,016 = 0,64 m² de surface, 45 % de transmission et 1,6 deg² de champ, soit une étendue efficace (A·η·Ω) environ **20 fois** celle du compact B (0,30 m² × 33 % × 0,23 deg²). S'y ajoutent un ciel limité à 0,8 nm par raie et l'absence de pénalité multiplex.

Ce calcul favorise Dragonfly, car il ignore :

- **la vitesse :** un filtre de 0,8 nm couvre ±180 km/s en Hα. Il ne contient pas la fenêtre de ±300 à ±500 km/s demandée, et il ne mesure ni vitesse ni largeur ;
- **le continu :** il faudrait une pose hors bande par raie, donc au moins ×2 en temps sur les cibles avec continu (M33, NGC 891, Virgo) ;
- **[NII] 6548 et le mélange des raies :** le FTS les sépare à R = 5000, pas le filtre ;
- **les filtres eux-mêmes :** des filtres de 0,8 nm pour [OII], Hβ et [SII] sur 40 objectifs restent hypothétiques.

Pour l'argument du dossier (« un FTS reste compétitif face aux systèmes **dispersifs** grâce à son champ »), le bon point de comparaison est LVM. À 35″, le compact 4×B bat LVM sur Cygnus (×4), W4/W5 (×5), NGC 6888 (×6), M33 (×1,2) et Virgo (×2,3) ; seul NGC 891 lui échappe (×1,1). Il le fait en apportant la cinématique à R = 5000 contre ≈ 4000 pour LVM, et 3″ en plus. Face à un imageur à filtres, l'argument est l'information spectrale, pas la vitesse.

## Résultat (mode fenêtre)

L'ETC est **3 à 12 fois plus lent** que le modèle simple pour tous les FTS (pose seule). En temps total, l'écart est souvent plus petit à 35″, parce que les frais y dominent. LVM est proche (×1 à ×3,5).

Instrument le plus rapide (ETC, meilleur des deux F²), **hors Dragonfly équivalent** :

| Niche | 3″ | 35″ |
|---|---|---|
| 1. Cygnus Loop | SITELLE CCD 557 h (compact 4×B : 570 h) | compact 4×B 4,8 h |
| 2. W4/W5 | compact 4×B 235 h | compact 4×B 2,0 h |
| 3. NGC 6888 | SITELLE + EMCCD 1,5 h | compact 4×B 0,07 h |
| 4. M33 | compact 4×B 336 h | LVM 1,8 h (compact 4×B : 2,5 h) |
| 5. NGC 891 | SITELLE CCD 211 h | LVM 1,7 h |
| 6. Virgo | compact 4×B 996 h | compact 4×B 7,1 h |

Le comptage de photons (F² = 1) bat toujours le mode amplifié (F² = 2), d'un facteur 1,8 à 2,3 sur la pose.

## D'où viennent les écarts > 2 (FTS)

J'ai décomposé numériquement quelques cas (Cygnus/THÉSÉE 3″ et 35″, Virgo/compact, NGC 891/THÉSÉE). Le rapport de temps est le produit de trois facteurs :

| Facteur | Valeur mesurée (temps) | Cause |
|---|---|---|
| **Mesure du SNR de raie dans l'ETC** | ×7,2 à ×10,6 pour une raie, **×15 à ×21 pour [SII] 6716+6731** | Voir ci-dessous |
| Ciel | ×0,44 à ×0,57 (ETC moins brillant) | SkyCalc sombre ≈ moitié du continuum AB ×1,3 du modèle simple dans les bandes étroites |
| Détecteur EMCCD, F² = 2 | ×2,14 à ×2,75 au lieu de ×2 | En plus de F² = 2 : CIC 0,0015 e⁻/pixel/lecture et bruit de lecture 0,1 e⁻ à 16,7 im/s, sur tous les pixels binnés (le modèle simple les ignore) |

Exemple : Cygnus/THÉSÉE 3″ donne 7,6 × 1,07 × 0,57 = 4,7, et le rapport mesuré est 4,67.

**Facteur dominant, la mesure de raie.** Le modèle simple suppose SNR = L/√N_tot : tout le flux de la raie est dans un seul élément, de bruit √N_tot. Dans l'ETC, deux choses s'ajoutent :

1. Chaque bin spectral d'un interférogramme unilatéral a un bruit √(2 N_tot), c'est-à-dire la partie réelle avec la rampe de Mertz. C'est un facteur ×2.
2. `snr.py` (`line_snr_diff`) **somme une fenêtre de ±1,5 FWHM**, soit environ 3 bins indépendants, et ajoute l'erreur du fond mesuré sur les flancs. C'est un facteur ×3,7.

Avec un interférogramme bilatéral, j'obtiens le même total (×7,7). L'écart ne dépend donc pas de ce choix. Le facteur varie de 7 à 10 selon la position de la raie par rapport aux bins. Pour [SII], le doublet est mesuré sur deux fenêtres, donc avec le bruit de deux fenêtres.

Le point 2 est un choix de mesure, pas une limite physique. L'option `--snr ajustement` le remplace par un ajustement du profil (voir plus haut). Le gain est de ×1,5 à ×3,1 sur la pose. Il faut décider quelle convention est la bonne avant de citer des temps absolus. Pour les rapports iFTS/IFU de la figure 1, l'effet est moindre, parce que les deux branches utilisent la même fenêtre.

**SITELLE (cubes séquentiels).** Les rapports sont plus faibles (×3 à ×9) pour le CCD. Le modèle simple compte 2 ports de lecture et 2·R·B/λ lectures. L'ETC compte un seul port et ses propres pas (environ 1,2·R·B/λ, interférogramme unilatéral). Il lit aussi 4 pixels de 1,5″ au lieu de 5,5 pixels de 1,28″ par élément de 3″. Le bruit de lecture pèse donc moins. Pour SITELLE + EMCCD (×3,4 à ×10), le modèle simple ne met aucun bruit de lecture. L'ETC, lui, a 81 pixels de 0,33″ par élément, chacun avec CIC et lecture à 16,7 im/s.

**LVM.** Le rapport vaut ×1 quand la pose minimale de 900 s domine. Les écarts sont de ×3,5 pour NGC 891 (limité par [SII]) et ×2,2 pour Virgo (limité par [NII]). L'explication est la même : fenêtre de ±1,5 FWHM, soit 3 bins, chacun avec ~10 e⁻ de lecture par pose de 900 s, et doublet [SII] sur deux fenêtres. Je n'ai pas décomposé ce cas numériquement.

**Dragonfly** (Virgo 3″) : ×1,14, entièrement dû au passage en séquence (Hα puis [NII] au lieu des deux à la fois). À filtre égal, le résultat était ×0,97.

## Hypothèses imposées par l'ETC ou choisies faute d'indication (à valider)

1. **Ciel** : `etc/data/sky/dark.fits`, ESO SkyCalc (masse d'air 1, PWV 3,5 mm, flux solaire 130). Même ciel pour tous, sans extinction atmosphérique sur la source.
2. **Mesure de raie** : fenêtre de ±1,5 FWHM, avec fond estimé sur les flancs (de 3 à 8 FWHM). Voir plus haut.
3. **FTS** : ILS sinc sans apodisation, interférogramme unilatéral, ordre maximal compatible avec la bande. **R = 5000 en Hα pour THÉSÉE et le compact** : la spec ne le donne pas, je l'ai repris de `cases.py`. Pour SITELLE, le R de chaque filtre est converti en R(Hα) (constant en nombre d'onde).
4. **Multibande** : un seul interférogramme sur [λmin, λmax] des bandes, avec une scène masquée hors des bandes étroites. Les groupes (centre, étendue) sont ceux du modèle simple.
5. **Efficacité de modulation** : l'ETC n'accepte qu'une valeur scalaire. J'applique EM(λ) au signal de chaque raie, ce qui est équivalent puisque le bruit ne dépend pas de EM. Pour le compact, j'ai interpolé linéairement entre tes trois points (0,45 / 0,62 / 0,77).
6. **EMCCD** : Nüvü HNu 1024 « gamma » de l'ETC, à 16,7 im/s, gain 5000, CIC 0,0015, obscurité 0,002 e⁻/s, lecture 0,1 e⁻. En comptage de photons, l'efficacité est de 0,91. Aucun dépassement de λ > 0,3 n'est apparu (pas de coïncidences).
7. **CCD** : obscurité de 0,002 e⁻/pixel/s (comme `run_cases.py`).
8. **Élément** : le binning est entier, et le pixel est ajusté à élément/n pour que l'élément fasse exactement 3″ ou 35,3″. Exemples : compact 1,5″ au lieu de 1,7″, SITELLE CCD 1,5″ au lieu de 1,28″, THÉSÉE 0,75″ au lieu de 0,7″. LVM utilise un carré de même aire que la fibre de 35,3″ ; les autres instruments, un carré de 35,3″ (comme le modèle simple).
9. **Raies** : σ = 20 km/s (valeur par défaut de l'ETC), au repos. [SII] est réparti 0,58 / 0,42 entre 6716 et 6731 ; [OII] compte comme une seule raie. [NII] 6548 et [OIII] 4959 ne sont pas inclus, comme dans le modèle simple ; leurs photons manquent au multiplex.
10. **Valeurs reprises du modèle simple** (absentes de la spec) : obstruction de THÉSÉE 0,35, frais de THÉSÉE 5 min, frais de Dragonfly 300 s (ici par filtre et par pointé), LVM 3 e⁻ × 12 pixels par bin.
11. **LVM** : le spectrographe de l'ETC a une FWHM constante en Å (1,64 Å), donc R ≈ 2300 à 372 nm. Les nuits par an de LVM et de Dragonfly ne sont pas données, donc pas de durée calendaire pour eux.
12. **Dragonfly équivalent** : un filtre de 0,8 nm par raie requise, y compris [SII], Hβ et [OII] que le vrai DSLM n'a pas. Pour [SII], un seul filtre de 2,2 nm couvre les deux raies. Les 40 objectifs observent un filtre à la fois, donc les poses s'additionnent. Transmission de 45 % à toutes les longueurs d'onde. Pas de soustraction du continu hors bande. Le modèle simple multiplie le ciel par 1,32, l'ETC utilise le ciel SkyCalc dans un filtre de 0,8 nm. Une lecture toutes les 1800 s.
13. **Différences mineures de valeurs** : surface de SITELLE 8,2 m² (8,16 dans le modèle simple), champ du compact 29′ (28,7′). Le nombre de pointés est le même.
