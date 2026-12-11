# Concept C1, version 4 : écarts et hypothèses

Calcul du 2026-11-28 avec `niches/c1/run_c1_v4.py`, puis `niches/c1/run_c1_v4_omm.py` et `run_c1_v4_omm_zenith.py` pour les cas OMM des premières années (branche `etc-verif`). **Le cœur de l'ETC n'est pas modifié.**

- **Détails :** `c1_v4_detail.csv` (v4), `c1_v4_omm_detail.csv` (OMM référence) et `c1_v4_omm_zenith_detail.csv` (OMM zénith). Les EM sont dans `em.csv`.
- **ρ :** rapport du temps total (t_point × nombre de champs, frais compris) à celui de SITELLE à Calar Alto ; ρ < 1 veut dire que l'instrument est plus rapide.
- **Référence de C1 :** site sombre, transmission nominale, PV_M = 1/60.
- **Brillances :** elles sont **observées** (Hα mesuré, déjà éteint). A_V s'applique seulement en différentiel à partir de Hα : F(raie) = F(Hα) × rapport intrinsèque × 10^(−0,4·A_V·[k(λ) − k(Hα)]). L'extinction atmosphérique s'applique en plus à chaque raie de la source.

## 1. EM de C1 et de SITELLE

| Raie | SITELLE (ORB, λ/30) | **C1, PV_M = 1/60** | C1, 1/40 | C1, 1/24 |
|---|---|---|---|---|
| Hβ 486,1 | 0,812 | **0,813** | 0,772 | 0,653 |
| [O III] 500,7 | 0,836 | **0,836** | 0,796 | 0,680 |
| Hα 656,3 | 0,822 | **0,822** | 0,799 | 0,729 |
| [S II] 673,1 | 0,841 | **0,841** | 0,819 | 0,750 |

Le contrôle (0,81 / 0,84 / 0,82) est vérifié. Avec PV_M = 1/60, l'EM de C1 coïncide avec celle de SITELLE à 10⁻³ près.

## 2. Coût du cube vert par rapport au cube rouge

Colonnes « vert/rouge » : t_point(vert) / t_point(rouge). Colonnes « somme » : temps total rouge + vert, avec son ρ entre parenthèses.

| Instrument | Cygnus vert/rouge | Cygnus somme | M33 vert/rouge | M33 somme | W4/W5 vert/rouge | W4/W5 somme |
|---|---|---|---|---|---|---|
| SITELLE Calar Alto | 0,52 | 693 h (1) | 0,27 | 227 h (1) | 0,34 | 344 h (1) |
| SITELLE CFHT | 0,51 | 661 h (0,95) | 0,27 | 211 h (0,93) | 0,34 | 325 h (0,95) |
| THÉSÉE OMM | 2,1 | 570 h (0,82) | 0,47 | 320 h (1,41) | 0,54 | 280 h (0,81) |
| **C1 sombre, nominale** | **1,9** | **221 h (0,32)** | **0,38** | **172 h (0,76)** | **0,41** | **116 h (0,34)** |
| C1 sombre, optimisée | 2,1 | 174 h (0,25) | 0,41 | 131 h (0,58) | 0,43 | 89 h (0,26) |

**ρ du cube vert seul** (C1 sombre nominale) : Cygnus 0,61, M33 0,98, W4/W5 0,38.

- **SN2 à R = 1000 (235 pas) :** le vert est relativement bon marché pour SITELLE, avec moins de frais et moins de bruit multiplex qu'en SN3. C1 et THÉSÉE observent le vert à R ≈ 4700.
- **SN2 à R = 5000** (1167 pas, résolution comparable à C1) : le cube vert de SITELLE prend 714 h (Cygnus), 126 h (M33) et 270 h (W4/W5). Le ρ de C1 sur ce cube tombe à 0,20, 0,38 et 0,12.
- **Cygnus vert :** Hβ observé ≈ 6 R contre 34 R en [O III], donc Hβ limite partout.
- **M33 vert :** au temps du critère Hβ, [O III] 5007 atteint un SNR d'environ 7 (SITELLE) à 8,4 (C1). C'est une estimation en √t.

## 3. Effet de A_V (niche 9 face à la niche 2, W4/W5, A_V = 3)

Avec A_V = 3, Hβ observé = 50/2,86 × 0,38 = 6,7 R au-dessus de l'atmosphère, et 5,6 R après l'atmosphère. Le cube rouge n'est pas touché, puisque Hα est observé.

| Instrument | Rouge (niche 2) | Vert, A_V = 0 | Vert, A_V = 3 (niche 9) | Facteur vert | ρ vert |
|---|---|---|---|---|---|
| SITELLE | 257 h | 49 h | 87 h | ×1,8 | 1 |
| THÉSÉE OMM | 182 h | 22 h | 98 h | ×4,5 | 1,12 |
| C1 sombre, nominale | 82 h | 7,1 h | 33 h | ×4,7 | 0,38 |

- **Pourquoi les facteurs diffèrent :** Hβ perd 1,04 mag (×0,38) par rapport à Hα. C1 et THÉSÉE, limités par le fond, paient ×4,5 à ×4,7 en temps ; SITELLE ne paie que ×1,8, car ses frais fixes par pas pèsent lourd à ce niveau.
- **Rapport vert/rouge de C1 :** il passe de 0,09 (A_V = 0) à 0,41 (A_V = 3).
- **ρ de C1 sur le vert :** il passe de 0,14 à 0,38. C1 reste plus rapide que SITELLE, mais son avantage diminue.

## 4. v2 → v4 sur les niches rouges

Les niches rouges sont calculées avec A_V = 0, cas retenu à ta demande. Le différentiel complet, en sensibilité, ne change le temps que de −0,1 à −2 %. Seule exception : W4/W5, où [S II] gagne 7 % par rapport à Hα avec A_V = 3 (k = 0,79 contre 0,818), soit −5 % de temps pour SITELLE et −12 % pour C1 (cas `A_V différentiel` du détail).

| Niche (ρ de C1 sombre nominale) | v2 (EM 0,72) | v4 | Effet de l'EM(λ) |
|---|---|---|---|
| 1. Cygnus Loop | 0,23 | 0,165 | −28 % |
| 2. W4/W5 | 0,44 | 0,32 | −27 % |
| 3. NGC 6888 | 0,16 | 0,127 | −21 % |
| 4. M33 | 0,95 | 0,70 | −27 % |
| 5. NGC 891 | 5,0 | 3,64 | −27 % |
| 6. Virgo | 1,13 | 0,87 | −23 % |

(0,72/0,822)² = 0,77 : c'est le gain attendu.

**Figure 1 (W4/W5, cube rouge) :**
- SITELLE : t_point = **2,85 h** ;
- C1 ×1, site sombre : **10,3 h** ;
- THÉSÉE : 2,42 h ;
- C1 ×1 OMM, premières années : **15,1 h** à 600 h/an.

**Comparaison v3 → v4 sur la Cygnus Loop** (C1 sombre nominale / SITELLE) :

| Cube | v3 | v4 | Ce qui change |
|---|---|---|---|
| Rouge (niche 1) | 76,7 h / 458 h (ρ = 0,167) | 75,3 h / 455 h (ρ = 0,165) | presque rien : k(λ) raie par raie, A_V = 0 |
| Vert (niche 7) | 10,8 h / 414 h (ρ = 0,026) | 146 h / 238 h (ρ = 0,61) | Hβ entre dans le critère et devient limitant ; rapports de choc ; SN2 passe de R = 5000 à R = 1000 ; différentiel A_V = 0,3 (−0,1 mag sur Hβ) |

Le ρ très bas de la v3 sur le vert venait de deux choix : un critère sur [O III] seul et SN2 à R = 5000, où les frais de SITELLE dominent.

## 5. Sensibilités (ρ de C1 ×1)

| Niche | Référence | PV_M = 1/40 | PV_M = 1/24 | Traitements optimisés | OMM référence | C1 ×4 (réf.) |
|---|---|---|---|---|---|---|
| 1. Cygnus rouge | **0,165** | 0,17 | 0,21 | 0,125 | 0,26 | 0,041 |
| 2. W4/W5 rouge | **0,32** | 0,34 | 0,40 | 0,24 | 0,47 | 0,080 |
| 3. NGC 6888 | **0,127** | 0,13 | 0,155 | 0,10 | 0,165 | 0,032 |
| 4. M33 rouge | **0,70** | 0,74 | 0,88 | 0,52 | 1,15 | 0,17 |
| 5. NGC 891 | **3,6** | 3,8 | 4,6 | 2,7 | 6,2 | 0,91 |
| 6. Virgo | **0,87** | 0,92 | 1,10 | 0,66 | 1,42 | 0,22 |
| 7. Cygnus vert | **0,61** | 0,68 | 0,95 | 0,49 | 1,00 | 0,15 |
| 8. M33 vert | **0,98** | 1,09 | 1,52 | 0,79 | 1,89 | 0,25 |
| 9. W4/W5 vert | **0,38** | 0,42 | 0,59 | 0,31 | 0,68 | 0,096 |

- **Front d'onde :** PV_M = 1/24 coûte 25 % de temps dans le rouge et 55 % dans le vert.
- **Traitements optimisés :** ils font gagner 20 à 25 %.

## 6. C1 à l'OMM (premières années)

**Deux cas de ciel**, d'après les mesures SQM et TESS-W de la Réserve de ciel étoilé : valeur typique de 21,5 à 21,85 mag/arcsec² au zénith, contre ≈ 21,75 à San Pedro Mártir. Ces facteurs viennent de ta demande ; je n'ai pas consulté les mesures elles-mêmes.

| Cas | Continuum, rouge | Continuum, vert | Usage |
|---|---|---|---|
| **(a) OMM zénith** | × 1,17 | × 1,29 | cibles hautes, ciel typique au zénith |
| **(b) OMM référence** | × 1,41 | × 1,6 | cibles à 45–50° de hauteur, vers les dômes lumineux |

**Commun aux deux cas :**
- **Ciel :** raies d'airglow inchangées.
- **Extinction :** k = 0,15 (rouge) et 0,22 (vert) mag par masse d'air, à masse d'air 1,3, appliquée à la source.
- **Seeing :** 1,8″, qui ne compte que pour les PN.
- **Heures disponibles :** 600 h/an, avec une sensibilité à 400 h.
- **Configuration :** C1 ×1, transmission nominale, EM de référence.
- **THÉSÉE :** recalculé sous chaque ciel pour une comparaison directe.
- **Dans les fichiers :** les sites s'appellent « OMM zénith » et « OMM référence ».

### 6.1 Facteur de temps OMM / site sombre (C1 nominale, temps total)

| Cas | Cygnus R | W4/W5 R | NGC 6888 | M33 R | NGC 891 | Virgo | Cygnus V | M33 V | W4/W5 V | PN m = 23 | PN m = 26 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| **(a) Zénith** | **1,39** | **1,33** | **1,22** | **1,45** | **1,48** | **1,43** | **1,40** | **1,58** | **1,50** | **1,59** | **2,04** |
| (b) Référence | 1,56 | 1,47 | 1,30 | 1,65 | 1,71 | 1,64 | 1,63 | 1,92 | 1,79 | 1,84 | 2,52 |

- **Zénith par rapport à référence :** le zénith fait gagner 6 à 13 % de temps dans le rouge, 14 à 18 % dans le vert et 13 à 19 % pour les PN.
- **Ce qui reste à l'OMM même au zénith :** un facteur de 1,2 à 1,6 sur les sources étendues. Deux causes y contribuent : l'extinction (0,20 mag en rouge contre 0,10 au site sombre, soit environ ×1,2 en temps pour une source limitée par le fond) et le ciel (continu 1,17/0,89 = 1,3 fois plus brillant qu'au site sombre).
- **PN :** elles paient en plus le seeing (0,903 du flux dans 3″ à 1,8″, contre 0,994 à 1,2″), d'où un facteur de 1,6 à 2,0 au zénith.

### 6.2 Ce qui tient en un an à l'OMM (600 h)

Temps total de C1, avec la durée calendaire en années à 600 h/an, puis à 400 h/an.

| Niche | (a) Zénith | (b) Référence | Référence, PV_M = 1/24 | Verdict (zénith / référence) |
|---|---|---|---|---|
| 1. Cygnus rouge | 104 h (0,17 / 0,26) | 117 h (0,20 / 0,29) | 147 h | faisable |
| 7. Cygnus vert | 205 h (0,34 / 0,51) | 237 h (0,40 / 0,59) | 367 h | faisable |
| Cygnus rouge + vert | 309 h (0,52 / 0,77) | 355 h (0,59 / 0,89) | 514 h | faisable seul dans l'année |
| 2. W4/W5 rouge | 109 h (0,18 / 0,27) | 121 h (0,20 / 0,30) | 152 h | faisable |
| 9. W4/W5 vert | 50 h (0,08 / 0,13) | 60 h (0,10 / 0,15) | — | faisable |
| 3. NGC 6888 | 0,4 h | 0,4 h | — | trivial |
| 4. M33 rouge | 181 h (0,30 / 0,45) | 206 h (0,34 / 0,52) | — | faisable |
| 8. M33 vert | 75 h (0,12 / 0,19) | 91 h (0,15 / 0,23) | — | faisable |
| 5. NGC 891 | 350 h (0,58 / 0,87) | 404 h (0,67 / 1,01) | — | faisable / à la limite |
| 6. Virgo | 1117 h (1,9 / 2,8) | 1275 h (2,1 / 3,2) | — | **hors de portée** dans les deux cas |
| 10. PN, 4 deg², m = 25 | 146 h (0,24 / 0,36) | 179 h (0,30 / 0,45) | 270 h | faisable |
| 10. PN, 4 deg², m = 25,5 | 358 h (0,60 / 0,90) | 441 h (0,73 / 1,10) | 666 h | faisable / à la limite |
| 10. PN, 4 deg², m = 26 | 888 h (1,5 / 2,2) | 1094 h (1,8 / 2,7) | 1655 h | **hors de portée** dans les deux cas |

- **Exemple d'année à 600 h :** Cygnus rouge + vert, puis W4/W5 rouge + vert, soit 468 h au zénith (536 h en référence). Autre choix : M33 rouge + vert (256 h / 297 h) plus les PN jusqu'à m = 25 (146 h / 179 h).
- **Durées cumulées :** les niches 1 à 9 prennent ensemble 2190 h (3,7 ans) au zénith et 2510 h (4,2 ans) en référence. Virgo en représente la moitié.
- **Ce qui ne passe pas à l'OMM :** Virgo, et les PN à m = 26 sur 4 deg². Au site sombre, Virgo passe en 779 h (1,0 an à 800 h/an) et les PN à m = 26 en 435 h (0,54 an).
- **Bilan :** le ciel du zénith fait passer NGC 891 et les PN à m = 25,5 de « à la limite » à « faisable dans l'année ».

### 6.3 C1 face à THÉSÉE à l'OMM (même ciel)

Temps total THÉSÉE / C1 en heures ; rapport C1/THÉSÉE entre parenthèses.

| Niche | (a) Zénith | (b) Référence |
|---|---|---|
| 1. Cygnus rouge | 174 / 104 h (0,60) | 194 / 117 h (0,61) |
| 2. W4/W5 rouge | 175 / 109 h (0,62) | 192 / 121 h (0,63) |
| 3. NGC 6888 | 0,31 / 0,41 h (1,32) | 0,31 / 0,43 h (1,40) |
| 4. M33 rouge | 203 / 181 h (0,89) | 231 / 206 h (0,89) |
| 5. NGC 891 | 117 / 350 h (2,98) | 135 / 404 h (2,99) |
| 6. Virgo | 872 / 1117 h (1,28) | 993 / 1275 h (1,28) |
| 7. Cygnus vert | 310 / 205 h (0,66) | 359 / 237 h (0,66) |
| 8. M33 vert | 79 / 75 h (0,95) | 96 / 91 h (0,95) |
| 9. W4/W5 vert | 77 / 50 h (0,65) | 92 / 60 h (0,65) |
| 10. PN, m = 23 / 24 / 25 / 26 (4 deg²) | 19 / 48 / 248 / 1490 h, contre 5,3 / 25 / 146 / 888 h (0,29 / 0,54 / 0,59 / 0,60) | 19 / 57 / 302 / 1833 h, contre 6,2 / 31 / 179 / 1094 h (0,33 / 0,54 / 0,59 / 0,60) |

- **Effet du ciel sur la comparaison :** il est presque nul, puisque les deux instruments sont sous le même ciel et que le changement du ciel déplace leurs temps d'autant.
- **Où C1 est plus lent que THÉSÉE :** sur les cibles qui tiennent dans 1 ou 2 champs THÉSÉE (NGC 6888, NGC 891, Virgo), car son ouverture est 5,9 fois plus petite.
- **Où C1 est plus rapide :** sur les grandes cibles, 1,05 à 1,7 fois plus vite en temps total, grâce à 9,5 fois plus de surface par champ.
- **En durée calendaire :** avec 600 h/an contre 280 h/an, C1 boucle chaque grande cible 2,3 à 3,5 fois plus tôt que THÉSÉE.

**Hypothèses de l'OMM :**
- **Raies de pollution :** aucune n'est ajoutée (Hg 435,8 et 546,1 nm, Na 589 nm), comme demandé. Aucune ne tombe dans nos bandes, et le continu des DEL est représenté par les facteurs en vert (× 1,29 ou × 1,6).
- **Ciel mesuré :** il n'y a sur le disque que des images SpIOMM brutes (2014, calibration et distorsion), sans spectre du ciel étalonné ; les deux cas reposent donc sur tes facteurs SQM et TESS-W.
- **Extinction :** k est constant dans chaque cube.
- **Cas pessimiste PV_M = 1/24 :** calculé en référence seulement (niches 1, 2, 7 et 10).
- **Anciennes lignes OMM de la v4 :** ciel × 1,41 partout, k(λ), masse d'air 1,2, 800 h/an. Elles restent dans les CSV sous le site « OMM (ciel initial v4) ».
- **`figure1_inputs.csv` :** il contient deux lignes « premières années », C1 ×1 à 600 h/an, W4/W5 rouge : **13,7 h** (zénith) et **15,1 h** (référence).
- **Calendrier :** la colonne `duree_calendaire_ans_400h` donne la sensibilité à 400 h/an.
- **C1 ×4 à l'OMM :** non calculé.

## Niche 10 : PN du halo de M31 (`pn_M31.csv`)

Temps pour SNR ≥ 5 sur [O III] 5007 dans un élément de 3″ (cube vert). m5007 est apparente et aucune extinction n'est ajoutée. La fraction du flux dans 3″ vaut **0,994** au site sombre (seeing 1,2″, appliquée à SITELLE et à C1) et **0,903** à l'OMM (1,8″, appliquée à C1 et à THÉSÉE). 4 deg² font 11 champs C1, 120 champs SITELLE et 100 champs THÉSÉE.

| m5007 | SITELLE : t_point / 4 deg² | C1 sombre : t_point / 4 deg² | C1 OMM référence : t_point / 4 deg² | C1 OMM référence, PV_M = 1/24 : 4 deg² | THÉSÉE OMM référence : 4 deg² |
|---|---|---|---|---|---|
| 23 | 0,45 h / 53 h | 0,31 h / **3,4 h** | 0,56 h / 6,2 h | 8,9 h | 19 h (min. de cadence) |
| 24 | 0,63 h / 76 h | 1,24 h / **14 h** | 2,8 h / 31 h | 46 h | 57 h |
| 25 | 1,21 h / 146 h | 6,7 h / **73 h** | 16 h / 179 h | 270 h | 302 h |
| 25,5 | 1,96 h / 235 h | 16 h / **177 h** | 40 h / 441 h | 666 h | 740 h |
| 26 | 3,5 h / 425 h (2,7 ans) | 40 h / **435 h (0,54 an)** | 99 h / 1094 h (1,8 an) | 1655 h (2,8 ans) | 1833 h (6,5 ans) |

- **OMM zénith :** voir le point 6.3 ; C1 couvre les 4 deg² en 5,3 / 25 / 146 / 888 h à m = 23 / 24 / 25 / 26.
- **C1 sombre face à SITELLE :** C1 est 16 fois plus rapide à m = 23 et aussi rapide à m = 26. En durée calendaire, il va 5 fois plus vite à m = 26 (0,54 an contre 2,7 ans).
- **Profondeur atteinte :** `pn_M31.csv` donne t(m) tous les 0,5 mag. Le temps de C1 est multiplié par 1,9 à 2,5 par demi-magnitude (régime limité par le fond). Celui de SITELLE n'est multiplié que par 1,2 à 1,8, à cause des frais fixes.

## 7. Hypothèses ajoutées et paramètres absents

1. **SN2 :** ORB (`filter_SN2.hdf5`) donne l'ordre 6, un pas de 1680 nm et une bande de 479,8 à 513,2 nm, sans résolution. J'ai pris :
   - **R = 1000 à 500,7 nm**, la valeur de SIGNALS, déjà dans `config/instruments.yaml` ;
   - pas × cos 15,35°, ZPD 20 %, 4,1 s/pas, soit 235 pas ;
   - bande 482–513 nm.

   La sensibilité à R = 5000 est au point 2.
2. **Airglow :** l'inversion flux_ael / flux_arc est **déjà corrigée** dans `etc/sky.py` (commit b5b0676, test `test_a8_airglow_component_names`).
3. **Extinction interstellaire :** loi CCM89 (R_V = 3,1, domaine optique), codée dans le script. k = A/A_V vaut 1,164 (Hβ), 1,120 (5007), 0,818 (Hα), 0,815 (6583) et 0,792 (6731). Elle est appliquée **en différentiel** à partir de Hα ; les raies compagnes et le doublet [S II] prennent la valeur de leur raie principale.
4. **Extinction atmosphérique, site sombre et OMM de la v4 :** k(λ) = k_R × k_MK(λ)/k_MK(656,3), selon la forme de la courbe de Mauna Kea d'ORB, à masse d'air 1,2 ; cela donne k(Hβ) = 0,17 au site sombre. Pour l'OMM des premières années, voir la section 6.
5. **Niche 9 :** Hβ intrinsèque = Hα/2,86 (comme dans ton calcul), au lieu de Hβ/Hα = 0,3 dans la niche 2 ; [O III]/Hα = 0,5 est repris de la niche 2.
6. **Décalage des galaxies :** les raies restent au repos dans la scène. Les filtres sont élargis de ±v (300 km/s pour M33, 600 km/s pour les PN), ce qui équivaut à un filtre décalé.
7. **C1 dans le vert :** `optics_SN2` et `optics_SN3` d'ORB sont identiques ; « optics_SN2 × 0,94 » donne donc la même transmission (0,682 à 500,7 nm).
8. **THÉSÉE dans le vert :** transmission 0,35 et EM 0,90, comme dans le rouge.
9. **NGC 6888 :** la raie limitante est Hα ou [N II]6583 selon l'instrument ; les deux raies ont le même flux.
10. **PN :**
    - **Hβ :** Hα/2,86 = 0,105 × [O III] (non donné).
    - **Cube rouge :** non calculé, puisque le critère ne porte pas sur Hα.
    - **Ciel :** sans gaz diffus.
    - **Conversion :** m5007 = −2,5 log F − 13,74.
    - **Seeing de SITELLE :** non donné ; j'ai pris celui du site sombre (1,2″).
    - **Sensibilité SN2 à R = 5000 :** dans `pn_M31.csv`, sans fraction de PSF.
11. **Inchangé :**
    - comptage de photons partout, avec l'indication « PC saturé » sur les cibles brillantes (coïncidences comptées) ;
    - frais de 120 s + 120 s par cube ;
    - normalisation SITELLE/CFHT toujours ouverte (×1,3, `niches/VERIF_ETC.md`) : si SITELLE est réellement moins sensible, les ρ sont plus favorables à C1.
