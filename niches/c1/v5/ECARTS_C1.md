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

---

# v5 : balayage continu

Calcul du 2026-11-29 : `niches/c1/run_c1_v5.py`, mise en forme par `run_c1_v5_outputs.py`. Tous les fichiers sont dans `niches/c1/v5/` :
- `c1_v5_detail.csv`, `niches_C1.csv`, `figure1_inputs.csv`, `pn_M31.csv` ;
- `ephemerides_OMM.csv`, `calendrier_OMM.csv` ;
- `sitelle_v5_controle.csv`, `synthese.txt`, `run.log`.

**Ce qui est utilisé et ce qui reste inchangé :**
- **Code :** le cœur de l'ETC n'est pas modifié dans cette passe. La v5 utilise trois éléments, deux modules ajoutés au paquet et un mode déjà intégré :
  - `etc/emccd.py` (`FramedEMCCD`) ;
  - `etc/ephemeris.py` (`Site`, `Ephemeris`, `Visibility`, `MoonConstraint`) ;
  - le mode `scan_mode="continuous"` d'`Interferometer`.
- **Entrées physiques :** le ciel, les sites, les brillances, les bandes, les transmissions et les EM(λ) sont ceux de la v4.
- **SITELLE :** recalculé tel quel. Son t_point est identique à la v4, avec un écart maximal de 0 (contrôle 7).

## v5.1 Modèle et politique d'observation

- **Échantillonnage :**
  - le nombre de pas de Nyquist n_pas est celui de la v4 ;
  - la cadence vaut f = r_cam / x_cible, avec x_cible = 0,07 ;
  - le suréchantillonnage vaut s = f·T_cube / n_pas ;
  - si s < 2, on prend f = 2 n_pas / T_cube. Si cette cadence dépasse f_max, on fixe f = f_max et le cube est porté à T_min = 2 n_pas / f_max (635 s dans le rouge, 856 s dans le vert).
- **Stockage :** les trames sont co-additionnées à s_stock = 4 si s ≥ 4. Sinon, chaque échantillon stocké est une trame (s_stock effectif = s).
  - **Perte d'EM :** l'ETC applique sinc(σΔ) raie par raie, avec Δ = pas de Nyquist / s_stock effectif. Les valeurs sont dans les colonnes `EM_continu_<raie>`.
- **Comptage :** m = η x + CIC + D t_trame, avec une variance N (e^m − 1) sur les pixels **natifs**.
  - **Pixels natifs :** l'élément de 3″ contient 1,91 pixel natif de 2,17″ pour C1 et 18,4 pixels de 0,70″ pour THÉSÉE. Voir le point 3 de v5.7.
  - **Contrôle 1 :** l'efficacité vaut 0,740 à x = 0,01 et 0,846 à x = 0,04. ✓
  - **Écart avec l'outil Nüvü :** son expression m/(1 − e^−m) avec η² diffère de la nôtre de moins de 0,3 % pour x ≤ 0,1. Cet écart reste sous le seuil de 2 %.
  - **Partage du flux :** x vaut la moitié du flux total, réparti entre les deux caméras.
  - **ZPD :** x_ZPD = x × max/moyenne de l'interférogramme ≈ 1,8–1,9 x, soit 0,12–0,13 à x = 0,07. Le drapeau ZPD ne se déclenche jamais.
- **Nuits :**
  - un cube par nuit : N_nuits = ⌈pose / T_vis_max⌉ ;
  - frais de 240 s par nuit (pointé + laser) ;
  - le balayage continu ne modélise pas de temps de retour du miroir. Il n'est donc pas compté.
- **C1 au site sombre :** aucune éphéméride. Les cubes sont découpés avec le T_vis_max de l'OMM, faute de latitude pour le site sombre. Cela ne change que N_nuits et les frais.
- **Mode amplifié analogique (F² = 2), colonne de référence :** il demande ×1,76 de pose par rapport au comptage (×1,55 sur NGC 6888 au cube minimal). Voir `c1_v5_detail.csv`, cas « réf. mode EM ».

## v5.2 Rapports v5/v4 (t_point, même ciel)

Le rapport compare chaque cas à son équivalent v4 :
- C1 au site sombre : la v4 « principal » ;
- C1 et THÉSÉE à l'OMM : les compléments OMM de la v4, ciels « OMM référence » et « OMM zénith » ;
- PN : la v4 avec la fraction de PSF.

| Niche | C1 sombre nom. | C1 sombre opt. | C1 OMM réf. | C1 OMM zén. | THÉSÉE OMM réf. | THÉSÉE OMM zén. |
|---|---|---|---|---|---|---|
| 1. Cygnus Loop (rouge) | 1,05 | 1,05 | 1,05 | 1,05 | 1,05 | 1,05 |
| 2. W4/W5 (rouge) | 1,06 | 1,05 | 1,06 | 1,06 | 1,06 | 1,06 |
| 3. NGC 6888 | **1,18** | **1,17** | 1,09 | 1,12 | **1,57** | **1,57** |
| 4. M33 (rouge) | 1,06 | 1,06 | 1,06 | 1,06 | 1,06 | 1,06 |
| 5. NGC 891 | 1,06 | 1,06 | 1,06 | 1,06 | 1,06 | 1,06 |
| 6. Virgo | 1,06 | 1,06 | 1,06 | 1,06 | 1,06 | 1,06 |
| 7. Cygnus Loop (vert) | 1,06 | 1,05 | 1,05 | 1,05 | 1,04 | 1,04 |
| 8. M33 HII (vert) | 1,05 | 1,05 | 1,06 | 1,06 | 1,05 | 1,05 |
| 9. W4/W5 (vert) | 1,05 | 1,05 | 1,05 | 1,05 | 1,10 | 1,20 |
| 10. PN, m5007 = 23 | **1,19** | **1,20** | 1,08 | 1,14 | **1,64** | **1,64** |
| 10. PN, m5007 = 24 | 1,05 | 1,07 | 1,05 | 1,05 | 1,19 | 1,21 |
| 10. PN, m5007 = 25 et 26 | 1,05 | 1,06–1,07 | 1,05 | 1,05 | 1,05 | 1,05 |

À m5007 = 22 et 22,5, il n'existe pas de référence v4 : la v4 commençait à 23.

### Décomposition (rapport des poses = EM × comptage × résidu × cube minimal ; rapport des t_point = rapport des poses × frais)

Valeurs typiques, pour les cubes longs de C1 au site sombre et de THÉSÉE à l'OMM :

| Terme | Valeur | Origine |
|---|---|---|
| EM_continu⁻² à la raie limitante | **1,050** (Hα), 1,053 (Hβ) | sinc à s_stock = 4 : 0,975 en bord de bande |
| Comptage (η, CIC, coïncidences), eff_v4 / eff_v5 | **0,994–1,000** | la v4 comptait déjà η = 0,91, la CIC (0,0015) et les coïncidences, voir ci-dessous |
| Résidu | 0,996–1,008 | arrondis du nombre d'échantillons, dérive de la normalisation de l'ajustement |
| Cube minimal | 1 (×2,08–2,42 sur NGC 6888 et PN m = 23 pour THÉSÉE) | — |
| Frais par nuit | 0,96–1,008 | 240 s par nuit au lieu de 240 s par pointé |

Les cas courts ont un ratio plus élevé, parce que s y est bloqué près de 2 :
- **C1 :** NGC 6888 et PN à m = 23–23,5. L'EM_continu y vaut 0,90 au bord bleu, soit un terme EM de 1,19–1,22.
- **THÉSÉE :** NGC 6888, PN à m ≤ 24 et W4/W5 vert (s = 2,8). Pour NGC 6888 et la PN à m = 23, le terme EM s'ajoute au cube minimal, deux fois plus long qu'en v4 (857 s au lieu de 428 s). Le terme « résidu » (0,65–0,77) absorbe le fait que la pose de la v4 était déjà au plancher de cadence.

**Contrôle 4 (ratio attendu ×1,17–1,25) : non retrouvé, pour une raison identifiée.** L'attendu supposait une v4 à F² = 1 sans perte. Or la v4 utilisait déjà le comptage de photons (`Detector.hnu1024`) avec :
- η = 0,91 sur le signal ;
- une CIC de 0,0015 et une obscurité de 0,002 e⁻/s ;
- la variance des coïncidences N(e^λ − 1) ;
- une cadence choisie pour λ ≤ 0,1.

Son efficacité était donc déjà de 0,85, contre 0,853 en v5. Il ne reste que le terme EM_continu : ×1,05 sur les cubes longs, ×1,19–1,23 sur les cubes au minimum de cadence.

## v5.3 Flux, cadence et régime (contrôles 2, 3 et 5)

| Cas | e⁻/s/pixel/caméra v5 | Modèle indépendant | Écart |
|---|---|---|---|
| THÉSÉE OMM réf., W4/W5 | 0,568 | 0,67 | −15 % |
| THÉSÉE OMM réf., Virgo | 0,256 | 0,30 | −15 % |
| C1 sombre, Cygnus Loop | 0,799 | 0,85 | −6 % |
| C1 OMM réf., Cygnus Loop | 1,02 | 1,2 | −15 % |
| C1 sombre, M33 vert | 0,326 | 0,44 | −26 % |

Tous les écarts restent dans ±30 %.

**Régime (contrôle 3) :**
- **Valeurs atteintes :** x = 0,07 partout, eff_PC = 0,852–0,853, facteur de coïncidence 1,03 et x_ZPD ≤ 0,13. Aucun cas principal ne dépasse x = 0,1.
- **Exceptions, cubes au minimum de cadence (x de 0,02 à 0,05) :**
  - THÉSÉE : NGC 6888 (x = 0,025, eff = 0,825) et PN à m ≤ 23 ;
  - C1 : PN à m ≤ 23.

**Suréchantillonnage (contrôle 5) :**
- **THÉSÉE, W4/W5 rouge :** s = 14,6 (f = 8,1 i/s, cube de 2,64 h). Attendu : environ 15. ✓
- **C1 sombre, Cygnus Loop :** s = 30,1 (f = 11,4 i/s, cube de 3,88 h). Attendu : environ 30. ✓
- **Autres cubes longs :** s = 12 à 89.
- **Cadences retenues :** 3,2 à 16 i/s.

## v5.4 Cadence et nuit : cas limites

- **Cadence maximale atteinte (`fps_depasse`, cube porté au minimum) :**
  - THÉSÉE : NGC 6888 (ciels référence et zénith) et PN à m ≤ 23 (≤ 23,5 au zénith) ;
  - C1 au site sombre : PN à m ≤ 22,5 (nominale) et ≤ 23 (optimisée) ;
  - C1 à l'OMM : PN à m = 22 (≤ 22,5 au zénith).
  - Dans ces cas, s = 2 et la pose dépasse ce que demande le SNR. **Le cube est rallongé** jusqu'au minimum ; rien n'est tronqué.
- **Temps par nuit (`nuit_depassee`) :** jamais atteint. T_cube ≤ T_vis_max par construction, et T_min (≤ 856 s) reste très inférieur à T_vis_max.
- **Cadence à flux élevé :** elle n'est jamais atteinte dans les cas principaux, où r_cam/0,07 ≤ 16 i/s. Elle l'est dans les variantes à 8,6 i/s et à x_cible = 0,03 (voir v5.7).

## v5.5 Calendrier OMM (`ephemerides_OMM.csv`, `calendrier_OMM.csv`)

**Conditions de calcul :**
- **Période :** l'année 2031, au pas de 5 min.
- **Site :** latitude 45,455° N et longitude 71,153° O, valeurs de `config.spiomm.orb`. L'altitude est de 1111 m, alors que `config.spiomm.orb` donne 1100 m ; l'écart est sans effet.
- **Nuit :** Soleil sous −18°, soit 2907 h de nuit astronomique sur l'année.
- **Hauteur minimale :** 30°.
- **Coordonnées :** celles de la demande (pas de `SkyCoord.from_name` hors ligne).

| Cible | T_vis_max (A) | Date | Saison (≥ 2 h pour au moins la moitié des nuits du mois) | h/an (A) | h/an (B) | h/an à 40° (A) |
|---|---|---|---|---|---|---|
| Cygnus Loop | 6,92 h | 28 août | mai à déc. | 1084 | 645 | 864 |
| W4/W5 | 11,50 h | 29 nov. | juil. à mars | 1946 | 1094 | 1559 |
| NGC 6888 | 6,83 h | 26 août | avr. à déc. | 1179 | 704 | 928 |
| M33 | 10,08 h | 20 oct. | août à janv. | 1361 | 753 | 1120 |
| NGC 891 | 10,75 h | 5 nov. | août à févr. | 1566 | 865 | 1296 |
| Virgo (NGC 4569) | 7,92 h | 29 mars | déc. à mai | 986 | 547 | 755 |
| M31 (halo) | 9,92 h | 17 oct. | juil. à janv. | 1469 | 839 | 1231 |

**Contrôle 6 :**
- **Cygnus Loop :** l'été est retrouvé. Le bloc maximal tombe fin août, quand les nuits rallongent, alors que la culmination à minuit a lieu fin juillet.
- **Virgo :** printemps, culmination à 57,6° (masse d'air 1,185). ✓
  - **Fenêtre :** ce n'est **pas** la plus courte en durée par nuit. Les nuits de mars sont longues, et la Cygnus Loop (6,9 h) ou NGC 6888 ont un T_vis_max plus court.
  - **Masse d'air :** Virgo a en revanche la masse d'air moyenne la plus élevée (1,41 sur un cube de 7,9 h) et le moins d'heures par an.
- **W4/W5 :** il n'est pas circumpolaire à 30°, puisque sa hauteur minimale est de 16,5°. Il est observable au moins 2 h par nuit de juillet à mars, la plus longue saison. ✓

**Effet de la Lune (cas B : séparation > 30° et Lune couchée ou éclairée à moins de 50 %) :**
- **Heures observables :** −40 à −45 % sur toutes les cibles.
- **T_vis_max :** −0,25 h au plus.
- **Années nécessaires** (estimation par les heures) : ×1,3 à ×1,4.

**Années nécessaires à l'OMM.** f_clair reste un paramètre ; il est donné à 0,3, 0,4 et 0,5. Le tableau ci-dessous est à f_clair = 0,4 et compare trois estimations :
- **(a)** la formule demandée, nuits_totales / (N_nuits_dispo(≥ T_cube) × f_clair) avec T_cube = pose / ⌈pose / T_vis_max⌉ ;
- **(b)** la même formule avec des cubes plafonnés à 4 h ;
- **(c)** heures demandées / (heures observables par an × f_clair).

| Niche | Instrument | T_cube | Nuits/pointé | Nuits totales | (a) | (b) 4 h | (c) heures | ETC (600 / 280 h/an) |
|---|---|---|---|---|---|---|---|---|
| 1. Cygnus Loop R | C1 OMM réf. | 6,07 h | 1 | 20 | 1,11 | 0,56 | 0,28 | 0,21 |
| 2. W4/W5 R | C1 OMM réf. | 7,91 h | 2 | 16 | 0,32 | 0,37 | 0,16 | 0,21 |
| 4. M33 R | C1 OMM réf. | 9,08 h | 8 | 24 ‡ | 1,71 | 0,85 | 0,40 | 0,37 |
| 5. NGC 891 | C1 OMM réf. | 10,7 h | 40 | 40 ‡ | **14,3** | 1,48 | 0,69 | 0,72 |
| 6. Virgo | C1 OMM réf. | 7,89 h | 170 | 170 ‡ | **212** | 6,46 | 3,43 | 2,26 |
| 7. Cygnus Loop V | C1 OMM réf. | 6,18 h | 2 | 40 ‡ | 2,78 | 1,21 | 0,58 | 0,42 |
| 10. PN, m = 26 | C1 OMM réf. | 9,47 h | 11 | 121 ‡ | **15,1** | 4,15 | 1,96 | 1,92 |
| 1. Cygnus Loop R | THÉSÉE réf. | 1,01 h | 1 | 188 ‡ | 1,75 | 1,75 | 0,47 | 0,73 |
| 4. M33 R | THÉSÉE réf. | 6,06 h | 2 | 40 ‡ | 0,87 | 1,09 | 0,45 | 0,88 |
| 6. Virgo | THÉSÉE réf. | 7,71 h | 27 | 135 ‡ | **33,8** | 5,10 | 2,66 | 3,75 |
| 10. PN, m = 26 | THÉSÉE réf. | 9,55 h | 2 | 200 ‡ | **31,2** | 6,94 | 3,27 | 6,87 |

‡ `large_programme` : plus de 20 nuits par niche. Interprété comme nuits **totales** de la niche, ce qui correspond à l'exemple de la PN à m = 26 (11 champs × 11 nuits).

**Lecture du tableau :**
- **(a) explose pour les longs pointés.** Un cube de durée T_vis_max n'est possible que les 1 à 20 nuits de l'année les plus favorables. Il faut donc **plafonner T_cube** pour les *large programmes* ; c'est la variante (b).
- **(a) et (b) surestiment les cubes courts.** Pour THÉSÉE sur 188 champs d'une heure, elles comptent une nuit par champ, alors qu'on enchaînerait plusieurs champs par nuit. L'estimation (c) n'a pas ce défaut.
- **Cohérence avec les heures de l'ETC (c contre ETC) :**
  - **C1 :** (c) est proche de l'ETC (600 h/an), ou plus long d'un facteur jusqu'à 1,5. Une seule cible offre 400 à 780 h observables × f_clair = 0,4 par an.
  - **THÉSÉE :** (c) est plus court que l'ETC (280 h/an), car une cible offre plus d'heures que le budget de THÉSÉE.
  - **Conclusion :** les heures de l'ETC restent la référence pour la figure 1, et le calendrier sert de borne par cible.

**Partage du ciel :**
- **Le chevauchement est presque total.** Le groupe d'été (Cygnus Loop et NGC 6888, mai à décembre) et le groupe d'automne (M33, NGC 891, W4/W5 et M31, de juillet ou août à janvier ou février) partagent **août à novembre**.
- **Ces quatre mois cumulent** pour C1 à l'OMM (ciel référence) :
  - Cygnus Loop R + V : 373 h ;
  - M33 R + V : 316 h ;
  - W4/W5 R + V : 190 h ;
  - NGC 891 : 429 h ;
  - PN à m = 25 : 188 h.
- **Total :** environ 1500 h, soit 2,5 ans de C1 au rythme de 600 h/an. Virgo (décembre à mai) est la seule niche hors de cette fenêtre.

**Variante masse d'air :**
- **Masse d'air moyenne :** sur la meilleure fenêtre de durée T_cube, elle vaut 1,00–1,22, et 1,41 pour Virgo, au lieu de 1,3 fixe.
- **Effet sur la pose :** il est estimé par 10^(0,8 k ΔX), cas limité par le ciel. Il vaut 0,89–0,98, et 1,03 pour Virgo.
- **Conclusion :** la masse d'air fixe de 1,3 est légèrement pessimiste, sauf pour Virgo.

## v5.6 Effets sur ρ et sur la figure 1

**ρ = temps total / SITELLE (Calar Alto) :**

| Niche | v4 → v5, C1 sombre nom. | C1 OMM réf. | THÉSÉE OMM réf. |
|---|---|---|---|
| 1. Cygnus Loop R | 0,165 → **0,173** | 0,27 | 0,45 |
| 2. W4/W5 R | 0,32 → **0,338** | 0,50 | 0,79 |
| 3. NGC 6888 | 0,127 → **0,149** | 0,18 | 0,19 |
| 4. M33 R | 0,70 → **0,74** | 1,23 | 1,37 |
| 5. NGC 891 | 3,64 → **3,87** | 6,6 | 2,2 |
| 6. Virgo | 0,87 → **0,92** | 1,51 | 1,17 |
| 7. Cygnus Loop V | 0,61 → **0,65** | 1,05 | 1,58 |
| 8. M33 HII V | 0,98 → **1,04** | 2,0 | 2,1 |
| 9. W4/W5 V | 0,38 → **0,40** | 0,72 | 1,16 |

- **Effet sur ρ :** il augmente de 5 à 6 %, et de 17 % pour NGC 6888. Le classement des niches ne change pas.
- **M33 HII vert (C1 sombre) :** il passe juste au-dessus de 1.

**Figure 1 (W4/W5 rouge, t_point) :**

| Instrument | v4 | v5 |
|---|---|---|
| C1 sombre nominale | 10,27 h | **10,84 h** |
| C1 sombre optimisée | 7,77 h | 8,15 h |
| C1 OMM référence | 15,09 h | 15,96 h |
| C1 OMM zénith | 13,68 h | 14,51 h |
| THÉSÉE OMM référence | 2,57 h | 2,71 h |
| THÉSÉE OMM zénith | — | 2,47 h |

- **SITELLE :** inchangé (2,851 h à Calar Alto, 2,699 h au CFHT).
- **Durées calendaires :** elles augmentent dans les mêmes proportions (×1,05–1,06).
- **C1 ×4 :** il n'a pas été recalculé et ne figure plus dans `figure1_inputs.csv` v5.

## v5.7 Variantes (niches 1, 2, 4 R et 7 V ; C1 sombre nominale et THÉSÉE OMM réf.)

| Variante | t_point / cas principal | Remarques |
|---|---|---|
| f_max = 8,6 i/s et CIC 0,0015 | 0,992–0,999 | Sur C1 Cygnus et W4/W5, la cadence plafonne à 8,6 i/s et x monte à 0,093–0,099, toujours < 0,1. La CIC plus faible fait plus que compenser : eff = 0,855–0,860. |
| T_cube ≤ 4 h | 1,000–1,012 | La pose ne change pas ; seuls les frais par nuit augmentent (C1 M33 : 11 nuits au lieu de 5). Le calendrier en dépend beaucoup, voir l'estimation (b) en v5.5. |
| x_cible = 0,03 | 1,002–1,021 | Sur C1, la cadence plafonne à 16,7 i/s (x = 0,034–0,051). eff = 0,835–0,85. |
| x_cible = 0,15 | 1,021–1,074 | eff = 0,836, plus les pertes d'EM là où s descend sous 4 (THÉSÉE Cygnus R et V). |
| *Hors demande :* cadence relevée jusqu'à s_stock tant que x ≥ 0,05 | 0,94–1,00 | Le gain apparaît là où s < 4 : −6 % sur NGC 6888 (C1), W4/W5 vert (THÉSÉE) et PN à m = 23,5–24. |

**Ce que montrent les variantes :**
- **L'optimum est plat :** entre x = 0,03 et 0,15, t_point varie de moins de 2 %, en dehors des effets de s. ✓
- **Recommandation :** relever la cadence jusqu'à s ≥ s_stock (avec x ≥ 0,05) sur les cubes courts. Le coût est nul, et la perte d'EM y est la plus forte.

## v5.8 Points à noter

1. **Aucun bogue du cœur n'a été corrigé dans cette passe.**
2. **Fond en comptage :** dans `Detector`, le fond (CIC, obscurité) passe aussi par η : m = η(x + CIC + D t). La demande v5 pose m = η x + CIC + D t ; `FramedEMCCD` suit la demande. L'écart d'efficacité est de 1,7 % à x = 0,01 et de 0,3 % à x = 0,07.
3. **Pixels natifs (approximation de la v4, corrigée en v5) :**
   - **En v4 :** pour C1, l'élément de 3″ était **un seul pixel de calcul**, alors qu'il couvre 1,91 pixel natif de 2,17″. Le x par pixel valait donc 0,11 au lieu de 0,057, et la CIC était comptée sur 1 pixel au lieu de 1,91. Pour THÉSÉE, l'élément était formé de 16 pixels de 0,75″, au lieu de 18,4 pixels natifs de 0,70″.
   - **En v5 :** `FramedEMCCD.pixels_per_element` compte le fond et les coïncidences sur les pixels natifs.
   - **Effet net :** −0,2 % à +0,5 %. Les deux erreurs de la v4 se compensaient presque.
4. **Trames fractionnaires :** le nombre de trames par échantillon stocké n'est pas entier, et `FramedEMCCD` utilise la moyenne T/t_trame. `Detector` arrondit au contraire au-dessus, ce qui surestimerait la CIC aux faibles s.
5. **Cube minimal :** T_min = 2 n_pas / f_max vaut 635 s dans le rouge et 856 s dans le vert, comme attendu. Il est atteint là où la v4 était au plancher de cadence (NGC 6888 et PN pour THÉSÉE), ainsi que pour C1 sur les PN brillantes.
