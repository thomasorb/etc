# Concept C1, version 3 : écarts et hypothèses

Calcul du 2026-11-28 avec `niches/c1/run_c1_v3.py` (branche `etc-verif`). **L'ETC n'est pas modifié.** Le script réutilise `run_c1_v2.py` et `compare_niches_v2.py` ; l'EM de C1 passe à l'ETC sous forme de courbe tabulée (option `me_curve` existante, B7).

**Changements par rapport à la v2 :**
1. **EM de C1 :** elle dépend maintenant de λ (formule ci-dessous) au lieu d'être fixée à 0,72.
2. **Bande [O III] 5007 :** ajoutée avec Hβ pour C1, THÉSÉE et SITELLE (SN2).
3. **Deux niches [O III] :** numéros 7 et 8.

Tout le reste est comme en v2 :
- R = λ/FWHM ;
- sites sombre et OMM, masse d'air 1,2 ;
- transmissions de C1 nominale et optimisée ;
- SITELLE : ordre 8, ZPD 20 %, 4,1 s/pas ;
- ajustement de Fisher, `oversample` = 4, σ = 20 km/s, élément de 3″.

**Détails :**
- tous les cas : `c1_v3_detail.csv` ;
- EM de C1 terme par terme : `em_c1.csv` ;
- l'EM à chaque raie du critère est dans la colonne `EM_raies_critere` de `niches_C1.csv` et de `figure1_inputs.csv`.

## EM de C1

EM_C1(λ) = 4RT_SITELLE(λ) × [1 − 2π²·16²/λ²]² × exp(−2π²σ²/λ²) × 2J1(x)/x

- x = 2π·0,011·(0,25/206265)/(λ·10⁻⁹).
- σ² = 2[36·V_M + 4·V_SR·cos²30° + V_T], avec V = (PV·632,8/4)².
- Le 4RT est le fichier `SITELLE.4RT` d'ORB, déjà importé dans `etc/data/sitelle/4RT.csv`.

**Contrôle :** EM_C1 = **0,822 à Hα** et **0,836 à 500,7 nm**, conforme aux valeurs attendues (0,82 et 0,84).

À 656,3 nm, les termes valent :
- 4RT : 0,872 ;
- gigue : 0,977 ;
- front d'onde : 0,967 (σ = 26,9 nm) ;
- orthogonalité : 0,998.

| Raie | PV_M = 1/60 (réf.) | PV_M = 1/40 | PV_M = 1/24 | SITELLE (ORB) |
|---|---|---|---|---|
| Hβ 486,1 | 0,813 | 0,772 | 0,653 | 0,812 |
| [O III] 500,7 | **0,836** | 0,796 | 0,680 | 0,836 |
| Hα 656,3 | **0,822** | 0,799 | 0,729 | 0,822 |
| [N II] 658,4 | 0,821 | 0,798 | 0,729 | 0,821 |
| [S II] 6716+6731 (moyenne) | 0,840 | 0,817 | 0,749 | 0,840 |

Avec les PV de référence, l'EM de C1 coïncide avec celle de SITELLE à 10⁻³ près : les deux modèles de front d'onde donnent presque le même σ (26,9 nm pour C1, 27,5 nm pour SITELLE).

## Rapports de temps total C1 / SITELLE (Calar Alto, site sombre)

Le temps total vaut t_point × nombre de champs ; il inclut les frais. Un rapport < 1 veut dire que C1 est plus rapide.

| Niche | v2, C1 OMM nominale (EM 0,72) | **v3, C1 OMM nominale** | C1 OMM optimisée | C1 sombre nominale | C1 sombre optimisée | C1 ×4 OMM nominale | THÉSÉE OMM |
|---|---|---|---|---|---|---|---|
| 1. Cygnus Loop | 0,34 | **0,25** | 0,19 | 0,17 | 0,13 | 0,062 | 0,41 |
| 2. W4/W5 | 0,62 | **0,46** | 0,35 | 0,32 | 0,25 | 0,11 | 0,73 |
| 3. NGC 6888 | 0,20 | **0,16** | 0,13 | 0,13 | 0,10 | 0,041 | 0,12 |
| 4. M33 | 1,50 | **1,11** | 0,83 | 0,70 | 0,53 | 0,28 | 1,24 |
| 5. NGC 891 | 8,1 | **5,9** | 4,5 | 3,6 | 2,7 | 1,5 | 2,0 |
| 6. Virgo | 1,79 | **1,38** | 1,05 | 0,87 | 0,66 | 0,34 | 1,07 |
| 7. Cygnus Loop [O III]+Hβ | — | **0,045** | 0,036 | 0,026 | 0,021 | 0,011 | 0,10 |
| 8. PN du halo de M31 | — | **0,026** | 0,021 | 0,016 | 0,013 | 0,0064 | 0,092 |

- **Niches rouges (1 à 6) :** les temps de C1 baissent de 23 à 26 % par rapport à la v2. C'est l'effet attendu de l'EM (0,72/0,822)² = 0,77. Les rapports de THÉSÉE et de SITELLE au CFHT sont inchangés.
- **Figure 1 (W4/W5) :** t_point de C1 ×1 OMM nominale = **14,75 h** (20,01 h en v2). SITELLE 2,875 h et THÉSÉE 2,516 h ne changent pas.
- **Niches [O III] :** les rapports très bas viennent surtout des frais de SITELLE en SN2 à R = 5000 (voir la section suivante).

## Sensibilité au front d'onde (C1 ×1 nominale / SITELLE)

| Niche | OMM, 1/60 | OMM, 1/40 | OMM, 1/24 | Sombre, 1/60 | Sombre, 1/40 | Sombre, 1/24 |
|---|---|---|---|---|---|---|
| Cygnus | 0,25 | 0,26 | 0,31 | 0,17 | 0,18 | 0,21 |
| W4/W5 | 0,46 | 0,48 | 0,57 | 0,32 | 0,34 | 0,41 |
| NGC 6888 | 0,16 | 0,17 | 0,20 | 0,13 | 0,13 | 0,16 |
| M33 | 1,11 | 1,17 | 1,39 | 0,70 | 0,74 | 0,88 |
| NGC 891 | 5,9 | 6,3 | 7,5 | 3,6 | 3,9 | 4,6 |
| Virgo | 1,38 | 1,46 | 1,75 | 0,87 | 0,92 | 1,10 |
| Cygnus [O III] | 0,045 | 0,049 | 0,066 | 0,026 | 0,028 | 0,038 |
| PN de M31 | 0,026 | 0,028 | 0,037 | 0,016 | 0,017 | 0,022 |

PV_M = 1/40 (front d'onde réfléchi λ/6,7) coûte 5 à 9 % de temps ; PV_M = 1/24 (λ/4) coûte 26 % dans le rouge et 47 % à [O III]. La perte est plus forte dans le bleu parce que le terme de front d'onde varie en 1/λ².

## Niches [O III] : hypothèses et sensibilités

**Critère :** SNR ≥ 5 sur [O III]5007 seulement. Hβ et [O III]4959 sont dans la bande (filtre continu de 485 à 501 nm environ pour C1 et THÉSÉE, SN2 pour SITELLE) et comptent dans le bruit multiplex, mais aucun SNR n'est exigé sur eux. La raie limitante est donc toujours [O III]5007.

**7. Cygnus Loop [O III]+Hβ :** mêmes paramètres que la niche 1 (7,5 deg², Hα = 20 R, [O III]/Hα = 1,0, Hβ/Hα = 0,3, v = 500 km/s).

**8. PN du halo de M31 :** paramètres absents de la demande, à confirmer :
- **Flux :** m5007 = 23 (environ 3 mag sous la coupure de la FLPN, m* ≈ 20 à M31), soit F = 2,0 × 10⁻¹⁵ erg/s/cm². Il est étalé sur l'élément de 3″ × 3″ (**30 R équivalents**) : on suppose que toute la lumière de la PSF tombe dans l'élément (93 % à 99 % pour un seeing de 0,8″ à 1,2″).
- **Rapport :** [O III]5007/Hβ = 10.
- **Surface :** 50 deg² (ordre de grandeur d'un relevé MegaCam du halo), soit 132 champs C1 et 1488 champs SITELLE.
- **Fenêtre spectrale :** v = 600 km/s pour la largeur de bande (vitesses de M31 de −600 à 0 km/s). Les raies restent au repos dans la scène.
- **Sensibilité au flux :**

  | m5007 | SITELLE (h) | C1 OMM nominale / SITELLE | C1 sombre optimisée / SITELLE | THÉSÉE / SITELLE |
  |---|---|---|---|---|
  | 22 (76 R) | 2251 | 0,011 | 0,011 | 0,10 |
  | **23 (30 R)** | **2519** | **0,026** | **0,013** | **0,092** |
  | 25 (4,8 R) | 5249 | 0,34 | 0,13 | 0,60 |

  À m5007 = 22, C1 et THÉSÉE sont au minimum de cadence : 7151 pas à 16,7 im/s, soit 428 s de pose.

**SITELLE en SN2 :**
- **Réglages :** ordre 6, pas de 1680 nm × cos 15,35°, ZPD 20 %. La demande ne donne pas de R pour SN2 ; j'ai pris **R = 5000 à 500,7 nm** (λ/FWHM), la même valeur qu'en SN3, ce qui donne 1167 pas.
- **Frais :** 1167 pas × 4,1 s, soit 84 min par cube, contre 27 min de pose (PN) ou 18 min (Cygnus). Les frais dominent donc.
- **Sensibilité à la résolution :**

  | Niche | R SN2 = 5000 (1167 pas) | R = 2500 (584 pas) | R = 1000 (235 pas) |
  |---|---|---|---|
  | Cygnus [O III], SITELLE total | 414 h | 226 h | 113 h |
  | → C1 OMM nominale / SITELLE | 0,045 | 0,082 | 0,16 |
  | PN de M31, SITELLE total | 2519 h | 1357 h | 661 h |
  | → C1 OMM nominale / SITELLE | 0,026 | 0,048 | 0,098 |

  À R = 1000, SITELLE ne résout plus les vitesses de choc. C1 reste plus rapide d'un facteur 6 à 10 dans tous les cas, parce qu'il a 11 fois moins de champs à couvrir.

**Extinction dans le bleu :** la demande ne donne que k_R. J'ai mis k à l'échelle avec la courbe de Mauna Kea d'ORB : k(500,7)/k(656,3) = 2,0, soit k = 0,16 (sombre) et 0,30 (OMM). La transmission atmosphérique à masse d'air 1,2 vaut alors 0,838 et 0,717. Le ciel bleu est construit comme en v2 (continu × 0,89 ou × 1,41, raies d'airglow inchangées), recadré à 470–520 nm.

**Transmission de C1 dans le bleu :**
- Même chaîne qu'en v2, évaluée à λ : miroir CFHT³ × 0,96, optique SN3 × 0,94, QE 0,90, filtre en créneau.
- La courbe `optics_SN3` d'ORB est définie de 200 à 1000 nm ; elle est identique à `optics_SN2` et vaut 0,682 à 500,7 nm.
- La QE de C1 reste fixée à 0,90 comme en v2, alors que la QE des caméras de SITELLE baisse à 0,88 à 500,7 nm.

## Autres points

1. **Mode du détecteur :** comme en v2, le comptage de photons gagne partout, avec l'indication « PC saturé » sur les cibles brillantes (voir point 7 de la v2). Seule exception : à m5007 = 22, au minimum de cadence, les deux modes sont équivalents.
2. **Restent ouverts :**
   - la normalisation du SNR de SITELLE par rapport aux courbes du CFHT (×1,3 ; voir `niches/VERIF_ETC.md`) ;
   - la résolution SN2 de SITELLE pour les niches [O III] (à fixer selon la science visée).
