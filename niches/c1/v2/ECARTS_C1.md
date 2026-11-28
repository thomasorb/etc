# Concept C1, version 2 : écarts et hypothèses

Calcul du 2026-11-28 avec `niches/c1/run_c1_v2.py` (branche `etc-verif`). Une seule modification de l'ETC, avec ton accord : la correction des noms d'airglow dans `etc/sky.py` (point 1). Le script `niches/compare_niches_v2.py` accepte maintenant une transmission dépendant de λ.

- **Mesure :** ajustement de Fisher, `oversample` = 4, raies de σ = 20 km/s.
- **Élément :** 3″ × 3″.
- **Critère :** SNR ≥ 5 sur Hα, [NII]6583 et [SII]6716+6731 (sur les deux premières seulement si la niche n'a pas de [SII]).
- **Résolution :** **R = λ/FWHM partout.** C1 et THÉSÉE : R = 3500 à Hα, R(λ) = 3500·656,3/λ. SITELLE : R = 5000 (SN3), ordre 8, ZPD 20 %, 4,1 s/pas.
- **Détails :** tous les cas dans `c1_v2_detail.csv`, la chaîne de transmission dans `chaine_transmission.csv`.

## Chaîne de transmission à Hα (656,3 nm)

| Instrument | Termes | Non modulée | EM | Modulée (non modulée × EM) |
|---|---|---|---|---|
| SITELLE | miroir CFHT² = 0,817 ; optique SN3 = 0,640 ; filtre SN3 = 0,984 ; QE moyenne des caméras = 0,921 | **0,475** | 0,822 (4RT × gigue² × front d'onde) | **0,390** |
| C1, nominale | télescope = 0,904³ × 0,96 = 0,709 ; optique = 0,640 × 0,94 = 0,602 ; filtre = 1 (créneau) ; QE = 0,90 | **0,384** | 0,72 | **0,277** |
| C1, traitements optimisés | télescope = 0,97³ × 0,96 = 0,876 ; optique = 0,640 ; filtre = 1 ; QE = 0,90 | **0,505** | 0,72 | **0,364** |
| THÉSÉE | globale 0,35 (non détaillée, voir hypothèses) | 0,350 | 0,90 | 0,315 |

L'atmosphère multiplie la source seulement, pas le ciel : 10^(−0,4·k_R·1,2) = **0,915** au site sombre (k_R = 0,08) et **0,847** à l'OMM (k_R = 0,15).

## Rapports de temps total C1 ×1 / SITELLE (Calar Alto, site sombre)

Le temps total vaut t_point × nombre de champs ; il inclut les frais. Un rapport < 1 veut dire que C1 est plus rapide.

| Niche | Version 1 | C1 OMM, nominale | C1 OMM, optimisée | C1 sombre, nominale | C1 sombre, optimisée | C1 ×4 OMM, nominale | THÉSÉE OMM |
|---|---|---|---|---|---|---|---|
| 1. Cygnus Loop | 0,58 | **0,34** | 0,26 | 0,23 | 0,17 | 0,085 | 0,41 |
| 2. W4/W5 | 0,97 | **0,62** | 0,47 | 0,44 | 0,33 | 0,16 | 0,73 |
| 3. NGC 6888 | 0,46 | **0,20** | 0,16 | 0,16 | 0,13 | 0,051 | 0,12 |
| 4. M33 | 1,59 | **1,50** | 1,13 | 0,95 | 0,71 | 0,38 | 1,24 |
| 5. NGC 891 | 6,9 | **8,1** | 6,1 | 5,0 | 3,7 | 2,0 | 2,0 |
| 6. Virgo | 1,38 | **1,79** | 1,36 | 1,13 | 0,86 | 0,45 | 1,07 |

**SITELLE au CFHT** (3,6 m) au lieu de Calar Alto (3,5 m) : SITELLE va 2 à 9 % plus vite, et les rapports augmentent d'autant (1,02 à 1,09).

**Par rapport à la version 1 :**
- **SITELLE :** avec ses réglages réels (874 pas × 4,1 s, soit environ 60 min de frais par cube), elle est plus lente sur les grandes cibles. C1 y gagne : Cygnus 0,58 → 0,34, W4/W5 0,97 → 0,62.
- **C1 :** la transmission détaillée (0,384 non modulée, au lieu de 0,33 globale) l'aide un peu.
- **Ciel de l'OMM :** il pénalise C1 sur les cibles faibles (NGC 891, Virgo), où le rapport augmente.

## Sensibilité à l'EM (C1 ×1 nominale / SITELLE)

| Niche | OMM, EM 0,60 | OMM, EM 0,72 | OMM, EM 0,80 | Sombre, EM 0,60 | Sombre, EM 0,72 | Sombre, EM 0,80 |
|---|---|---|---|---|---|---|
| Cygnus | 0,49 | 0,34 | 0,27 | 0,33 | 0,23 | 0,18 |
| W4/W5 | 0,89 | 0,62 | 0,50 | 0,63 | 0,44 | 0,36 |
| NGC 6888 | 0,28 | 0,20 | 0,17 | 0,22 | 0,16 | 0,13 |
| M33 | 2,17 | 1,50 | 1,22 | 1,37 | 0,95 | 0,77 |
| NGC 891 | 11,6 | 8,1 | 6,5 | 7,1 | 5,0 | 4,0 |
| Virgo | 2,58 | 1,79 | 1,45 | 1,63 | 1,13 | 0,92 |

Le temps de C1 varie comme 1/EM² : ×1,44 entre 0,72 et 0,60, ×0,81 entre 0,72 et 0,80.

## Hypothèses et paramètres absents de l'ETC

1. **Bug de l'ETC, corrigé le 2026-11-28 :** dans `etc/sky.py`, les colonnes SkyCalc étaient mal nommées. `flux_ael` (raies d'émission atmosphérique) était chargée sous le nom `airglow_continuum`, et `flux_arc` (continu résiduel) sous `airglow_lines`. Les noms sont maintenant corrects (test `test_a8_airglow_component_names`). Mon script prend `airglow_lines` comme raies et tout le reste (continu d'airglow, zodiacal, lumière stellaire diffusée) comme continu ; c'est ce continu qui est multiplié par 0,89 (site sombre) ou 1,41 (OMM). Les résultats sont identiques avant et après la correction, et aucun calcul précédent n'utilisait ces deux noms.
2. **Masse d'air 1,2 :** l'émission du ciel SkyCalc est à masse d'air 1 et n'est pas remise à l'échelle ; les raies d'airglow sont inchangées comme demandé. Seule l'extinction grise k_R·1,2 est appliquée, à la source. Pour SITELLE, la courbe d'extinction de Mauna Kea d'ORB est remplacée par ce même k_R.
3. **SITELLE à Calar Alto :**
   - Surface de 7,5 m², valeur de la spec précédente pour le 3,5 m.
   - Même champ (11′) et même pixel (0,32″) qu'au CFHT ; le changement d'échelle au foyer n'est pas modélisé.
   - Même courbe de miroir (CFHT²).
   - Le filtre SN3 réel (0,984 à Hα) est compté. Il manque à ton rappel de la chaîne, mais il fait partie du modèle d'ORB.
4. **Pas de SITELLE :** ordre 8 avec un pas de 2943 nm × cos 15,35° (angle hors axe d'ORB), ZPD 20 %, R = 5000, soit **874 pas**. Le formulaire de l'ETC du CFHT donnait 842 pas, car il place σ_N un peu différemment. Cela fait 4 % de frais en plus.
5. **CCD de SITELLE :** 3,5 e⁻, 2 caméras.
6. **C1 :**
   - **Filtre multibande :** créneau de transmission 1 ; aucune courbe réelle n'est disponible. C'est optimiste de 5 à 10 % pour un vrai filtre.
   - **Pixel :** 37′/1024 = 2,17″, ramené à 3″ (binning 1).
   - **Raies d'airglow :** inchangées entre les sites.
7. **Comptage de photons (C1) :** avec un pixel de 3″, le flux dépasse 1,67 e⁻/pixel/s. Même à 16,7 im/s, on ne reste donc pas sous 0,1 e⁻/pixel/image (indication « PC saturé » dans `c1_v2_detail.csv`). L'ETC compte alors les pertes par coïncidence (variance N(e^λ − 1)), et le comptage reste plus rapide que le mode amplifié dans tous les cas. Un EMCCD plus rapide (sous-fenêtre) ou des pixels natifs non binnés supprimeraient ces pertes.
8. **THÉSÉE :** la transmission n'est pas détaillée dans la demande, j'ai gardé la valeur globale de 0,35 et EM = 0,90. Pour NGC 6888, la pose est portée au minimum de cadence (317 s).
9. **Frais :** 120 s de pointage et 120 s de laser par cube pour tous ; aucun temps mort en balayage continu.
10. **Niche de référence de la figure 1 :** W4/W5, comme avant.
11. **Restent ouverts** (voir `niches/VERIF_ETC.md`) : l'ETC donne un SNR environ 1,3 fois plus grand que les courbes précalculées du CFHT pour SITELLE. Si SITELLE est réellement moins sensible, les rapports sont plus favorables à C1.
