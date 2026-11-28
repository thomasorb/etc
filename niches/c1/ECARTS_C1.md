# Concept C1 : écarts et hypothèses

Calcul du 2026-11-28 avec `niches/c1/run_c1.py` (branche `etc-verif`, ETC non modifié).

- **Mesure :** ajustement de Fisher, `oversample` = 4, raies de σ = 20 km/s.
- **Élément :** 3″ × 3″.
- **Critère :** SNR ≥ 5 sur Hα, [NII]6583 et [SII]6716+6731 (sur les deux premières seulement si la niche n'a pas de [SII]).
- **Détails :** sensibilités et pose/frais séparés dans `c1_detail.csv`.

## Rapports de temps total C1 / SITELLE par niche

Le temps total vaut t_point × nombre de champs ; il inclut les frais.

| Niche | Ancien C1 ×1 / SITELLE | **Nouveau C1 ×1 / SITELLE** | Nouveau C1 ×4 / SITELLE | Champs SITELLE / C1 | Raie limitante |
|---|---|---|---|---|---|
| 1. Cygnus Loop | 5,2 | **0,58** | 0,14 | 224 / 20 | [SII] |
| 2. W4/W5 | 2,4 | **0,97** | 0,24 | 90 / 8 | [SII] |
| 3. NGC 6888 | 12 | **0,46** | 0,12 | 2 / 1 | [NII] |
| 4. M33 | 2,8 | **1,59** | 0,40 | 24 / 3 | [SII] |
| 5. NGC 891 | 6,1 | **6,9** | 1,7 | 2 / 1 | [SII] |
| 6. Virgo | 1,8 | **1,38** | 0,35 | 6 / 1 | [NII] |

**Pourquoi les rapports baissent** (raisons qualitatives, non décomposées une à une) :
1. **Critère rouge.** Les anciens rapports demandaient aussi Hβ, [OIII] et [OII], des raies où l'ancien compact avait une EM de 0,45 à 0,62 et un fort bruit multiplex. C'est ce qui explique surtout Cygnus et NGC 6888, qui étaient limités par Hβ.
2. **Champ de 37′** au lieu de 29′ : 20 champs au lieu de 33 pour Cygnus.
3. **ETC corrigé :** la position des raies dans les bins (A2) et la cadence EMCCD (A6) favorisent les FTS en balayage continu.
4. **R = 3500 au lieu de 5000 :** une raie résolue gagne du SNR en FTS (A3).
5. **SITELLE :** deux caméras et frais par pas (283 × 3,25 s ≈ 15 min), au lieu de 15 min par cube avec une caméra.

**NGC 891 reste défavorable à C1.** Les deux instruments couvrent la cible en 1 ou 2 champs, donc le grand champ n'aide pas. Seules comptent la surface et la transmission, et C1 a 27 fois moins de surface que SITELLE.

## Sensibilités (C1 ×1 / SITELLE)

| Niche | Principal (EM 0,72 ; 3,25 s/pas) | EM = 0,60 | EM = 0,80 | SITELLE 3,8 s/pas | SITELLE, réglages de l'ETC du CFHT¹ |
|---|---|---|---|---|---|
| Cygnus | 0,58 | 0,83 | 0,47 | 0,55 | 0,26 |
| W4/W5 | 0,97 | 1,39 | 0,78 | 0,94 | 0,53 |
| NGC 6888 | 0,46 | 0,63 | 0,39 | 0,42 | 0,16 |
| M33 | 1,59 | 2,29 | 1,29 | 1,58 | 1,19 |
| NGC 891 | 6,9 | 9,9 | 5,6 | 6,9 | 6,3 |
| Virgo | 1,38 | 1,99 | 1,12 | 1,38 | 1,33 |

1. Ordre 8, pas de 2943 nm × cos 15,35°, R = λ/FWHM = 5000, 20 % du côté négatif du ZPD, 4,1 s/pas : 874 pas au lieu de 283.

- **EM :** le temps de C1 varie comme ~1/EM². Entre EM = 0,60 et EM = 0,80, le rapport varie d'un facteur 1,8.
- **Frais de SITELLE :** 3,8 s/pas au lieu de 3,25 change peu les rapports (≤ 8 %), car la pose domine en régime rouge.
- **Réglages actuels de l'ETC du CFHT :** ils donnent 3 fois plus de pas et rendent les rapports jusqu'à 2,8 fois plus favorables à C1 (peu d'effet sur NGC 891 et Virgo).

## Hypothèses et paramètres absents ou modifiés

1. **R(λ) :** l'énoncé écrit R(λ) = 3500·λ/656,3 nm, mais à Δσ constant **R(λ) = 3500·656,3/λ**. C'est ce qu'applique l'ETC, vérifié en A4. Pour [SII], l'écart entre les deux formules est de 2 %.
2. **Convention de R :** pour retrouver « SN3 à R = 5000 : ~280 pas », il faut MPD = R/(2σ_Hα). L'ETC, lui, définit R = λ/FWHM du sinc. J'ai donc passé R_ETC = R/1,2067 pour **tous** les instruments. En λ/FWHM, cela donne 4143 pour SITELLE et **2900 à Hα pour C1 et THÉSÉE**. Avec R_FWHM = 3500, C1 et THÉSÉE perdraient un peu de SNR (A3).
3. **SITELLE :** n = 17, δx = (n+1)·λmin/2 = 5823 nm, **ZPD 0 %**, soit 283 pas.
   - Ce ne sont pas les réglages réels : l'ETC du CFHT et ORB utilisent l'ordre 8 (2943 nm), 20 % de ZPD et **4,1 s/pas**. Le 3,25 s est l'ancienne valeur, en commentaire dans `param_Sitelle.txt`. Voir la colonne de sensibilité ci-dessus.
   - CCD à 3,5 e⁻ ; 2 caméras ; transmission et EM réelles d'ORB (EM ≈ 0,82 à Hα).
   - SN2 n'est pas nécessaire, puisque le critère ne contient que des raies rouges.
4. **C1, paramètres absents de l'énoncé :**
   - **Transmission :** 0,33 (valeur du compact B).
   - **Pixel :** 37′/1024 = 2,17″ (EMCCD de 1024 pixels comme THÉSÉE), binning 1, pixel ramené à 3″ pour l'élément.
   - **Frais :** 120 s de pointage et 120 s de laser par cube, aucun temps mort de balayage.
   - **Détecteur :** comptage de photons (plus rapide que le mode amplifié dans tous les cas).
   - **Bandes :** Hα+[NII] et [SII], avec [NII]6548 dans le bruit multiplex.
   - **ZPD :** 20 %.
5. **Obstruction du CDK700 :** 47 % en diamètre (fiche PlaneWave, à vérifier), soit A = 0,300 m².
6. **Étendue C1 / SITELLE :**
   - Avec un champ carré de 37′ × 37′ : **0,41**, au lieu de 0,43 attendu.
   - Avec un champ circulaire de 37′ : 0,32.
   - **Cohérence interne :** pupille de 22 mm × ±9,7° donne AΩ = 3,4e-5 m²·sr, contre 3,5e-5 m²·sr pour le télescope sur 37′ × 37′. Les chiffres concordent pour un champ carré.
7. **Angle interne ±9,7° :** ce paramètre n'existe pas dans l'ETC. Il n'a pas d'effet sur le SNR. La limite de résolution par pixel en bord de champ est d'environ 17 000, donc non limitante ; l'étalonnage en σ varie de 1,4 % à travers le champ et se corrige à la réduction.
8. **Seeing (1,2″ pour C1) :** l'ETC n'a pas de paramètre de PSF. Pour une source étendue binnée à 3″, il n'a aucun effet.
9. **Niche de référence de la figure 1 :** il n'existe pas de niche « région HII typique » dans `niches_etc.csv`. J'ai pris la plus proche, **2. HII du nord (W4/W5)** (Hα = 50 R).
10. **THÉSÉE :** R non donné, j'ai pris 3500 comme C1. Mêmes bandes rouges, EM 0,90, transmission 0,35, 1,6 m (obstruction 0,35), pixel 0,7″. NGC 6888 : la pose est portée au minimum de cadence (263 s).
11. **Ciel :** site non précisé, j'ai pris le ciel sombre de Paranal pour tous. Sous le ciel de l'OMM (+1 mag), C1 serait le plus pénalisé (petite ouverture).
12. **Bruit :** SNR = L/√(2·N_tot) à partir de la composante non modulée. C'est exactement ce que fait l'ETC (vérification A1).
13. **Restent ouverts** (voir `niches/VERIF_ETC.md`) : l'ETC donne un SNR environ 1,3 fois plus grand que les courbes précalculées du CFHT pour SITELLE. Si les performances réelles de SITELLE sont plus basses, les rapports sont plus favorables à C1.
