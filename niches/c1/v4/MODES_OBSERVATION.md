# Modes d'observation des cas niches (v4)

Produit par `niches/c1/scan_report_niches.py` avec `Interferometer.scan_report()`. Tableau complet : `modes_observation.csv`.

Les temps de pose sont ceux de la v4 (cas « principal ») ; ils n'ont pas été recalculés en mode continu. Pas et OPD effectifs (sans correction d'angle).

## Synthèse

| Niche | Instrument | Mode | Bande (nm) | Ordre | Pas (nm) | Pas total | Pose cube (s) | t/pas 1 passe (s) | fps 1 passe | Vitesse (nm/s) | R(Hα) | R([O III]) | sinc bord bleu |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1. Restes de SN (Cygnus Loop) | SITELLE | v4 (pas à pas) | 647.0-685.0 | 8 | 2838.01 | 874 | 3495 | 3.999 | 0.25 | — | 5010 | 6567 | — |
| 1. Restes de SN (Cygnus Loop) | THÉSÉE | v4 (pas à pas) | 653.2-674.7 | 0 | 326.60 | 5306 | 3262 | 0.615 | 1.63 | — | 3501 | 4588 | — |
| 1. Restes de SN (Cygnus Loop) | THÉSÉE | continu x2 | 653.2-674.7 | 0 | 163.30 | 10607 | 3262 | 0.308 | 3.25 | 530.9 | 3499 | 4587 | 0.900 |
| 1. Restes de SN (Cygnus Loop) | C1 x1 (sombre) | v4 (pas à pas) | 653.2-674.7 | 0 | 326.60 | 5306 | 13307 | 2.508 | 0.40 | — | 3501 | 4588 | — |
| 1. Restes de SN (Cygnus Loop) | C1 x1 (sombre) | continu x2 | 653.2-674.7 | 0 | 163.30 | 10607 | 13307 | 1.255 | 0.80 | 130.2 | 3499 | 4587 | 0.900 |
| 2. HII du nord (W4/W5) | SITELLE | v4 (pas à pas) | 647.0-685.0 | 8 | 2838.01 | 874 | 6441 | 7.370 | 0.14 | — | 5010 | 6567 | — |
| 2. HII du nord (W4/W5) | THÉSÉE | v4 (pas à pas) | 653.6-674.3 | 0 | 326.82 | 5302 | 8483 | 1.600 | 0.63 | — | 3500 | 4588 | — |
| 2. HII du nord (W4/W5) | THÉSÉE | continu x2 | 653.6-674.3 | 0 | 163.41 | 10601 | 8483 | 0.800 | 1.25 | 204.2 | 3500 | 4587 | 0.900 |
| 2. HII du nord (W4/W5) | C1 x1 (sombre) | v4 (pas à pas) | 653.6-674.3 | 0 | 326.82 | 5302 | 36742 | 6.930 | 0.14 | — | 3500 | 4588 | — |
| 2. HII du nord (W4/W5) | C1 x1 (sombre) | continu x2 | 653.6-674.3 | 0 | 163.41 | 10601 | 36742 | 3.466 | 0.29 | 47.1 | 3500 | 4587 | 0.900 |
| 3. Anneau WR (NGC 6888) | SITELLE | v4 (pas à pas) | 647.0-685.0 | 8 | 2838.01 | 874 | 913 | 1.045 | 0.96 | — | 5010 | 6567 | — |
| 3. Anneau WR (NGC 6888) | THÉSÉE | v4 (pas à pas) | 653.6-659.6 | 0 | 326.82 | 5302 | 317 | 0.060 | 16.70 | — | 3500 | 4588 | — |
| 3. Anneau WR (NGC 6888) | THÉSÉE | continu x2 | 653.6-659.6 | 0 | 163.41 | 10601 | 317 | 0.030 | 33.39 | 5456.3 | 3500 | 4587 | 0.900 |
| 3. Anneau WR (NGC 6888) | C1 x1 (sombre) | v4 (pas à pas) | 653.6-659.6 | 0 | 326.82 | 5302 | 961 | 0.181 | 5.52 | — | 3500 | 4588 | — |
| 3. Anneau WR (NGC 6888) | C1 x1 (sombre) | continu x2 | 653.6-659.6 | 0 | 163.41 | 10601 | 961 | 0.091 | 11.03 | 1802.6 | 3500 | 4587 | 0.900 |
| 4. M33 entier | SITELLE | v4 (pas à pas) | 647.0-685.0 | 8 | 2838.01 | 874 | 23025 | 26.344 | 0.04 | — | 5010 | 6567 | — |
| 4. M33 entier | THÉSÉE | v4 (pas à pas) | 653.6-674.3 | 0 | 326.82 | 5302 | 38812 | 7.320 | 0.14 | — | 3500 | 4588 | — |
| 4. M33 entier | THÉSÉE | continu x2 | 653.6-674.3 | 0 | 163.41 | 10601 | 38812 | 3.661 | 0.27 | 44.6 | 3500 | 4587 | 0.900 |
| 4. M33 entier | C1 x1 (sombre) | v4 (pas à pas) | 653.6-674.3 | 0 | 326.82 | 5302 | 149400 | 28.178 | 0.04 | — | 3500 | 4588 | — |
| 4. M33 entier | C1 x1 (sombre) | continu x2 | 653.6-674.3 | 0 | 163.41 | 10601 | 149400 | 14.093 | 0.07 | 11.6 | 3500 | 4587 | 0.900 |
| 5. DIG extraplanaire (NGC 891) | SITELLE | v4 (pas à pas) | 647.0-685.0 | 8 | 2838.01 | 874 | 112860 | 129.130 | 0.01 | — | 5010 | 6567 | — |
| 5. DIG extraplanaire (NGC 891) | THÉSÉE | v4 (pas à pas) | 653.6-674.3 | 0 | 326.82 | 5302 | 227610 | 42.929 | 0.02 | — | 3500 | 4588 | — |
| 5. DIG extraplanaire (NGC 891) | THÉSÉE | continu x2 | 653.6-674.3 | 0 | 163.41 | 10601 | 227610 | 21.471 | 0.05 | 7.6 | 3500 | 4587 | 0.900 |
| 5. DIG extraplanaire (NGC 891) | C1 x1 (sombre) | v4 (pas à pas) | 653.6-674.3 | 0 | 326.82 | 5302 | 848600 | 160.053 | 0.01 | — | 3500 | 4588 | — |
| 5. DIG extraplanaire (NGC 891) | C1 x1 (sombre) | continu x2 | 653.6-674.3 | 0 | 163.41 | 10601 | 848600 | 80.049 | 0.01 | 2.0 | 3500 | 4587 | 0.900 |
| 6. Queues en amas (Virgo) | SITELLE | v4 (pas à pas) | 647.0-685.0 | 8 | 2838.01 | 874 | 534980 | 612.105 | 0.00 | — | 5010 | 6567 | — |
| 6. Queues en amas (Virgo) | THÉSÉE | v4 (pas à pas) | 653.6-659.6 | 0 | 326.82 | 5302 | 691800 | 130.479 | 0.01 | — | 3500 | 4588 | — |
| 6. Queues en amas (Virgo) | THÉSÉE | continu x2 | 653.6-659.6 | 0 | 163.41 | 10601 | 691800 | 65.258 | 0.02 | 2.5 | 3500 | 4587 | 0.900 |
| 6. Queues en amas (Virgo) | C1 x1 (sombre) | v4 (pas à pas) | 653.6-659.6 | 0 | 326.82 | 5302 | 2805300 | 529.102 | 0.00 | — | 3500 | 4588 | — |
| 6. Queues en amas (Virgo) | C1 x1 (sombre) | continu x2 | 653.6-659.6 | 0 | 163.41 | 10601 | 2805300 | 264.626 | 0.00 | 0.6 | 3500 | 4587 | 0.900 |
| 7. Cygnus Loop, cube vert (chocs) | SITELLE | v4 (pas à pas) | 482.0-513.0 | 6 | 1620.07 | 235 | 2616 | 11.134 | 0.09 | — | 765 | 1003 | — |
| 7. Cygnus Loop, cube vert (chocs) | THÉSÉE | v4 (pas à pas) | 484.8-501.7 | 0 | 242.39 | 7148 | 7175 | 1.004 | 1.00 | — | 3500 | 4588 | — |
| 7. Cygnus Loop, cube vert (chocs) | THÉSÉE | continu x2 | 484.8-501.7 | 0 | 121.20 | 14293 | 7175 | 0.502 | 1.99 | 241.4 | 3500 | 4587 | 0.900 |
| 7. Cygnus Loop, cube vert (chocs) | C1 x1 (sombre) | v4 (pas à pas) | 484.8-501.7 | 0 | 242.39 | 7148 | 25996 | 3.637 | 0.27 | — | 3500 | 4588 | — |
| 7. Cygnus Loop, cube vert (chocs) | C1 x1 (sombre) | continu x2 | 484.8-501.7 | 0 | 121.20 | 14293 | 25996 | 1.819 | 0.55 | 66.6 | 3500 | 4587 | 0.900 |
| 8. Régions HII de M33, cube vert | SITELLE | v4 (pas à pas) | 482.0-513.0 | 6 | 1620.07 | 235 | 6027 | 25.646 | 0.04 | — | 765 | 1003 | — |
| 8. Régions HII de M33, cube vert | THÉSÉE | v4 (pas à pas) | 485.1-501.4 | 0 | 242.56 | 7144 | 18246 | 2.554 | 0.39 | — | 3501 | 4589 | — |
| 8. Régions HII de M33, cube vert | THÉSÉE | continu x2 | 485.1-501.4 | 0 | 121.28 | 14283 | 18246 | 1.277 | 0.78 | 94.9 | 3500 | 4587 | 0.900 |
| 8. Régions HII de M33, cube vert | C1 x1 (sombre) | v4 (pas à pas) | 485.1-501.4 | 0 | 242.56 | 7144 | 56541 | 7.914 | 0.13 | — | 3501 | 4589 | — |
| 8. Régions HII de M33, cube vert | C1 x1 (sombre) | continu x2 | 485.1-501.4 | 0 | 121.28 | 14283 | 56541 | 3.959 | 0.25 | 30.6 | 3500 | 4587 | 0.900 |
| 9. W4/W5, cube vert | SITELLE | v4 (pas à pas) | 482.0-513.0 | 6 | 1620.07 | 235 | 2288 | 9.735 | 0.10 | — | 765 | 1003 | — |
| 9. W4/W5, cube vert | THÉSÉE | v4 (pas à pas) | 485.1-501.4 | 0 | 242.56 | 7144 | 4465 | 0.625 | 1.60 | — | 3501 | 4589 | — |
| 9. W4/W5, cube vert | THÉSÉE | continu x2 | 485.1-501.4 | 0 | 121.28 | 14283 | 4465 | 0.313 | 3.20 | 387.9 | 3500 | 4587 | 0.900 |
| 9. W4/W5, cube vert | C1 x1 (sombre) | v4 (pas à pas) | 485.1-501.4 | 0 | 242.56 | 7144 | 14754 | 2.065 | 0.48 | — | 3501 | 4589 | — |
| 9. W4/W5, cube vert | C1 x1 (sombre) | continu x2 | 485.1-501.4 | 0 | 121.28 | 14283 | 14754 | 1.033 | 0.97 | 117.4 | 3500 | 4587 | 0.900 |
| 10. PN du halo de M31 (m5007 = 23) (m5007 = 23) | SITELLE | v4 (pas à pas) | 482.0-513.0 | 6 | 1620.07 | 235 | 396 | 1.684 | 0.59 | — | 765 | 1003 | — |
| 10. PN du halo de M31 (m5007 = 23) (m5007 = 23) | THÉSÉE | v4 (pas à pas) | 484.6-501.9 | 0 | 242.31 | 7151 | 428 | 0.060 | 16.70 | — | 3500 | 4588 | — |
| 10. PN du halo de M31 (m5007 = 23) (m5007 = 23) | THÉSÉE | continu x2 | 484.6-501.9 | 0 | 121.16 | 14297 | 428 | 0.030 | 33.39 | 4045.3 | 3499 | 4587 | 0.900 |
| 10. PN du halo de M31 (m5007 = 23) (m5007 = 23) | C1 x1 (sombre) | v4 (pas à pas) | 484.6-501.9 | 0 | 242.31 | 7151 | 848 | 0.119 | 8.43 | — | 3500 | 4588 | — |
| 10. PN du halo de M31 (m5007 = 23) (m5007 = 23) | C1 x1 (sombre) | continu x2 | 484.6-501.9 | 0 | 121.16 | 14297 | 848 | 0.059 | 16.85 | 2041.9 | 3499 | 4587 | 0.900 |
| 10. PN du halo de M31 (m5007 = 23.5) (m5007 = 23.5) | SITELLE | v4 (pas à pas) | 482.0-513.0 | 6 | 1620.07 | 235 | 643 | 2.737 | 0.37 | — | 765 | 1003 | — |
| 10. PN du halo de M31 (m5007 = 23.5) (m5007 = 23.5) | THÉSÉE | v4 (pas à pas) | 484.6-501.9 | 0 | 242.31 | 7151 | 638 | 0.089 | 11.20 | — | 3500 | 4588 | — |
| 10. PN du halo de M31 (m5007 = 23.5) (m5007 = 23.5) | THÉSÉE | continu x2 | 484.6-501.9 | 0 | 121.16 | 14297 | 638 | 0.045 | 22.40 | 2713.6 | 3499 | 4587 | 0.900 |
| 10. PN du halo de M31 (m5007 = 23.5) (m5007 = 23.5) | C1 x1 (sombre) | v4 (pas à pas) | 484.6-501.9 | 0 | 242.31 | 7151 | 1842 | 0.258 | 3.88 | — | 3500 | 4588 | — |
| 10. PN du halo de M31 (m5007 = 23.5) (m5007 = 23.5) | C1 x1 (sombre) | continu x2 | 484.6-501.9 | 0 | 121.16 | 14297 | 1842 | 0.129 | 7.76 | 940.1 | 3499 | 4587 | 0.900 |
| 10. PN du halo de M31 (m5007 = 24) (m5007 = 24) | SITELLE | v4 (pas à pas) | 482.0-513.0 | 6 | 1620.07 | 235 | 1062 | 4.517 | 0.22 | — | 765 | 1003 | — |
| 10. PN du halo de M31 (m5007 = 24) (m5007 = 24) | THÉSÉE | v4 (pas à pas) | 484.6-501.9 | 0 | 242.31 | 7151 | 1497 | 0.209 | 4.78 | — | 3500 | 4588 | — |
| 10. PN du halo de M31 (m5007 = 24) (m5007 = 24) | THÉSÉE | continu x2 | 484.6-501.9 | 0 | 121.16 | 14297 | 1497 | 0.105 | 9.55 | 1157.4 | 3499 | 4587 | 0.900 |
| 10. PN du halo de M31 (m5007 = 24) (m5007 = 24) | C1 x1 (sombre) | v4 (pas à pas) | 484.6-501.9 | 0 | 242.31 | 7151 | 4182 | 0.585 | 1.71 | — | 3500 | 4588 | — |
| 10. PN du halo de M31 (m5007 = 24) (m5007 = 24) | C1 x1 (sombre) | continu x2 | 484.6-501.9 | 0 | 121.16 | 14297 | 4182 | 0.293 | 3.42 | 414.2 | 3499 | 4587 | 0.900 |
| 10. PN du halo de M31 (m5007 = 24.5) (m5007 = 24.5) | SITELLE | v4 (pas à pas) | 482.0-513.0 | 6 | 1620.07 | 235 | 1793 | 7.631 | 0.13 | — | 765 | 1003 | — |
| 10. PN du halo de M31 (m5007 = 24.5) (m5007 = 24.5) | THÉSÉE | v4 (pas à pas) | 484.6-501.9 | 0 | 242.31 | 7151 | 3613 | 0.505 | 1.98 | — | 3500 | 4588 | — |
| 10. PN du halo de M31 (m5007 = 24.5) (m5007 = 24.5) | THÉSÉE | continu x2 | 484.6-501.9 | 0 | 121.16 | 14297 | 3613 | 0.253 | 3.96 | 479.4 | 3499 | 4587 | 0.900 |
| 10. PN du halo de M31 (m5007 = 24.5) (m5007 = 24.5) | C1 x1 (sombre) | v4 (pas à pas) | 484.6-501.9 | 0 | 242.31 | 7151 | 9787 | 1.369 | 0.73 | — | 3500 | 4588 | — |
| 10. PN du halo de M31 (m5007 = 24.5) (m5007 = 24.5) | C1 x1 (sombre) | continu x2 | 484.6-501.9 | 0 | 121.16 | 14297 | 9787 | 0.685 | 1.46 | 177.0 | 3499 | 4587 | 0.900 |
| 10. PN du halo de M31 (m5007 = 25) (m5007 = 25) | SITELLE | v4 (pas à pas) | 482.0-513.0 | 6 | 1620.07 | 235 | 3139 | 13.358 | 0.07 | — | 765 | 1003 | — |
| 10. PN du halo de M31 (m5007 = 25) (m5007 = 25) | THÉSÉE | v4 (pas à pas) | 484.6-501.9 | 0 | 242.31 | 7151 | 8874 | 1.241 | 0.81 | — | 3500 | 4588 | — |
| 10. PN du halo de M31 (m5007 = 25) (m5007 = 25) | THÉSÉE | continu x2 | 484.6-501.9 | 0 | 121.16 | 14297 | 8874 | 0.621 | 1.61 | 195.2 | 3499 | 4587 | 0.900 |
| 10. PN du halo de M31 (m5007 = 25) (m5007 = 25) | C1 x1 (sombre) | v4 (pas à pas) | 484.6-501.9 | 0 | 242.31 | 7151 | 23434 | 3.277 | 0.31 | — | 3500 | 4588 | — |
| 10. PN du halo de M31 (m5007 = 25) (m5007 = 25) | C1 x1 (sombre) | continu x2 | 484.6-501.9 | 0 | 121.16 | 14297 | 23434 | 1.639 | 0.61 | 73.9 | 3499 | 4587 | 0.900 |
| 10. PN du halo de M31 (m5007 = 25.5) (m5007 = 25.5) | SITELLE | v4 (pas à pas) | 482.0-513.0 | 6 | 1620.07 | 235 | 5782 | 24.604 | 0.04 | — | 765 | 1003 | — |
| 10. PN du halo de M31 (m5007 = 25.5) (m5007 = 25.5) | THÉSÉE | v4 (pas à pas) | 484.6-501.9 | 0 | 242.31 | 7151 | 21873 | 3.059 | 0.33 | — | 3500 | 4588 | — |
| 10. PN du halo de M31 (m5007 = 25.5) (m5007 = 25.5) | THÉSÉE | continu x2 | 484.6-501.9 | 0 | 121.16 | 14297 | 21873 | 1.530 | 0.65 | 79.2 | 3499 | 4587 | 0.900 |
| 10. PN du halo de M31 (m5007 = 25.5) (m5007 = 25.5) | C1 x1 (sombre) | v4 (pas à pas) | 484.6-501.9 | 0 | 242.31 | 7151 | 57028 | 7.975 | 0.13 | — | 3500 | 4588 | — |
| 10. PN du halo de M31 (m5007 = 25.5) (m5007 = 25.5) | C1 x1 (sombre) | continu x2 | 484.6-501.9 | 0 | 121.16 | 14297 | 57028 | 3.989 | 0.25 | 30.4 | 3499 | 4587 | 0.900 |
| 10. PN du halo de M31 (m5007 = 26) (m5007 = 26) | SITELLE | v4 (pas à pas) | 482.0-513.0 | 6 | 1620.07 | 235 | 11421 | 48.600 | 0.02 | — | 765 | 1003 | — |
| 10. PN du halo de M31 (m5007 = 26) (m5007 = 26) | THÉSÉE | v4 (pas à pas) | 484.6-501.9 | 0 | 242.31 | 7151 | 54440 | 7.613 | 0.13 | — | 3500 | 4588 | — |
| 10. PN du halo de M31 (m5007 = 26) (m5007 = 26) | THÉSÉE | continu x2 | 484.6-501.9 | 0 | 121.16 | 14297 | 54440 | 3.808 | 0.26 | 31.8 | 3499 | 4587 | 0.900 |
| 10. PN du halo de M31 (m5007 = 26) (m5007 = 26) | C1 x1 (sombre) | v4 (pas à pas) | 484.6-501.9 | 0 | 242.31 | 7151 | 140360 | 19.628 | 0.05 | — | 3500 | 4588 | — |
| 10. PN du halo de M31 (m5007 = 26) (m5007 = 26) | C1 x1 (sombre) | continu x2 | 484.6-501.9 | 0 | 121.16 | 14297 | 140360 | 9.817 | 0.10 | 12.3 | 3499 | 4587 | 0.900 |

## Rapports détaillés

### 1. Restes de SN (Cygnus Loop) | rouge | SITELLE | SN3 | v4 (pas à pas) | bande 647.0-685.0 nm | pose 3495 s

```
step-scan, order 8, step size: 2838.01 nm
OPD max: 0.198 cm
step nb on the longest side: 700
total step nb: 874
OPD min: -493814 nm, OPD max: 1983772 nm
time per step (one-pass mode): 4.00 s | fps: 0.3
time per step (two-pass mode): 2.00 s | fps: 0.5
time per step (four-pass mode): 1.00 s | fps: 1.0
Resolution @Halpha: 5010
Resolution @OIII: 6567
```

### 1. Restes de SN (Cygnus Loop) | rouge | THÉSÉE | multi | v4 (pas à pas) | bande 653.2-674.7 nm | pose 3262 s

```
step-scan, order 0, step size: 326.60 nm
OPD max: 0.139 cm
step nb on the longest side: 4245
total step nb: 5306
OPD min: -346525 nm, OPD max: 1386101 nm
time per step (one-pass mode): 0.61 s | fps: 1.6
time per step (two-pass mode): 0.31 s | fps: 3.3
time per step (four-pass mode): 0.15 s | fps: 6.5
Resolution @Halpha: 3501
Resolution @OIII: 4588
```

### 1. Restes de SN (Cygnus Loop) | rouge | THÉSÉE | multi | continu x2 | bande 653.2-674.7 nm | pose 3262 s

```
(Nyquist step size: 326.6 nm)
Oversampled step size: 163.30 nm
OPD max: 0.139 cm
step nb on the longest side: 8486
total step nb: 10607
OPD min: -346362 nm, OPD max: 1385611 nm
(Nyquist total step nb: 5303)
time per step (one-pass mode): 0.31 s | fps: 3.3 | scan velocity 531 nm/s
time per step (two-pass mode): 0.15 s | fps: 6.5 | scan velocity 1062 nm/s
time per step (four-pass mode): 0.08 s | fps: 13.0 | scan velocity 2124 nm/s
Resolution @Halpha: 3499
Resolution @OIII: 4587
```

### 1. Restes de SN (Cygnus Loop) | rouge | C1 x1 (sombre) | multi | v4 (pas à pas) | bande 653.2-674.7 nm | pose 13307 s

```
step-scan, order 0, step size: 326.60 nm
OPD max: 0.139 cm
step nb on the longest side: 4245
total step nb: 5306
OPD min: -346525 nm, OPD max: 1386101 nm
time per step (one-pass mode): 2.51 s | fps: 0.4
time per step (two-pass mode): 1.25 s | fps: 0.8
time per step (four-pass mode): 0.63 s | fps: 1.6
Resolution @Halpha: 3501
Resolution @OIII: 4588
```

### 1. Restes de SN (Cygnus Loop) | rouge | C1 x1 (sombre) | multi | continu x2 | bande 653.2-674.7 nm | pose 13307 s

```
(Nyquist step size: 326.6 nm)
Oversampled step size: 163.30 nm
OPD max: 0.139 cm
step nb on the longest side: 8486
total step nb: 10607
OPD min: -346362 nm, OPD max: 1385611 nm
(Nyquist total step nb: 5303)
time per step (one-pass mode): 1.25 s | fps: 0.8 | scan velocity 130 nm/s
time per step (two-pass mode): 0.63 s | fps: 1.6 | scan velocity 260 nm/s
time per step (four-pass mode): 0.31 s | fps: 3.2 | scan velocity 521 nm/s
Resolution @Halpha: 3499
Resolution @OIII: 4587
```

### 2. HII du nord (W4/W5) | rouge | SITELLE | SN3 | v4 (pas à pas) | bande 647.0-685.0 nm | pose 6441 s

```
step-scan, order 8, step size: 2838.01 nm
OPD max: 0.198 cm
step nb on the longest side: 700
total step nb: 874
OPD min: -493814 nm, OPD max: 1983772 nm
time per step (one-pass mode): 7.37 s | fps: 0.1
time per step (two-pass mode): 3.68 s | fps: 0.3
time per step (four-pass mode): 1.84 s | fps: 0.5
Resolution @Halpha: 5010
Resolution @OIII: 6567
```

### 2. HII du nord (W4/W5) | rouge | THÉSÉE | multi | v4 (pas à pas) | bande 653.6-674.3 nm | pose 8483 s

```
step-scan, order 0, step size: 326.82 nm
OPD max: 0.139 cm
step nb on the longest side: 4242
total step nb: 5302
OPD min: -346431 nm, OPD max: 1386050 nm
time per step (one-pass mode): 1.60 s | fps: 0.6
time per step (two-pass mode): 0.80 s | fps: 1.3
time per step (four-pass mode): 0.40 s | fps: 2.5
Resolution @Halpha: 3500
Resolution @OIII: 4588
```

### 2. HII du nord (W4/W5) | rouge | THÉSÉE | multi | continu x2 | bande 653.6-674.3 nm | pose 8483 s

```
(Nyquist step size: 326.8 nm)
Oversampled step size: 163.41 nm
OPD max: 0.139 cm
step nb on the longest side: 8481
total step nb: 10601
OPD min: -346431 nm, OPD max: 1385723 nm
(Nyquist total step nb: 5299)
time per step (one-pass mode): 0.80 s | fps: 1.2 | scan velocity 204 nm/s
time per step (two-pass mode): 0.40 s | fps: 2.5 | scan velocity 408 nm/s
time per step (four-pass mode): 0.20 s | fps: 5.0 | scan velocity 817 nm/s
Resolution @Halpha: 3500
Resolution @OIII: 4587
```

### 2. HII du nord (W4/W5) | rouge | C1 x1 (sombre) | multi | v4 (pas à pas) | bande 653.6-674.3 nm | pose 36742 s

```
step-scan, order 0, step size: 326.82 nm
OPD max: 0.139 cm
step nb on the longest side: 4242
total step nb: 5302
OPD min: -346431 nm, OPD max: 1386050 nm
time per step (one-pass mode): 6.93 s | fps: 0.1
time per step (two-pass mode): 3.46 s | fps: 0.3
time per step (four-pass mode): 1.73 s | fps: 0.6
Resolution @Halpha: 3500
Resolution @OIII: 4588
```

### 2. HII du nord (W4/W5) | rouge | C1 x1 (sombre) | multi | continu x2 | bande 653.6-674.3 nm | pose 36742 s

```
(Nyquist step size: 326.8 nm)
Oversampled step size: 163.41 nm
OPD max: 0.139 cm
step nb on the longest side: 8481
total step nb: 10601
OPD min: -346431 nm, OPD max: 1385723 nm
(Nyquist total step nb: 5299)
time per step (one-pass mode): 3.47 s | fps: 0.3 | scan velocity 47 nm/s
time per step (two-pass mode): 1.73 s | fps: 0.6 | scan velocity 94 nm/s
time per step (four-pass mode): 0.87 s | fps: 1.2 | scan velocity 189 nm/s
Resolution @Halpha: 3500
Resolution @OIII: 4587
```

### 3. Anneau WR (NGC 6888) | rouge | SITELLE | SN3 | v4 (pas à pas) | bande 647.0-685.0 nm | pose 913 s

```
step-scan, order 8, step size: 2838.01 nm
OPD max: 0.198 cm
step nb on the longest side: 700
total step nb: 874
OPD min: -493814 nm, OPD max: 1983772 nm
time per step (one-pass mode): 1.05 s | fps: 1.0
time per step (two-pass mode): 0.52 s | fps: 1.9
time per step (four-pass mode): 0.26 s | fps: 3.8
Resolution @Halpha: 5010
Resolution @OIII: 6567
```

### 3. Anneau WR (NGC 6888) | rouge | THÉSÉE | multi | v4 (pas à pas) | bande 653.6-659.6 nm | pose 317 s

```
step-scan, order 0, step size: 326.82 nm
OPD max: 0.139 cm
step nb on the longest side: 4242
total step nb: 5302
OPD min: -346431 nm, OPD max: 1386050 nm
time per step (one-pass mode): 0.06 s | fps: 16.7
time per step (two-pass mode): 0.03 s | fps: 33.4
time per step (four-pass mode): 0.01 s | fps: 66.8
Resolution @Halpha: 3500
Resolution @OIII: 4588
```

### 3. Anneau WR (NGC 6888) | rouge | THÉSÉE | multi | continu x2 | bande 653.6-659.6 nm | pose 317 s

```
(Nyquist step size: 326.8 nm)
Oversampled step size: 163.41 nm
OPD max: 0.139 cm
step nb on the longest side: 8481
total step nb: 10601
OPD min: -346431 nm, OPD max: 1385723 nm
(Nyquist total step nb: 5299)
time per step (one-pass mode): 0.03 s | fps: 33.4 | scan velocity 5456 nm/s
time per step (two-pass mode): 0.01 s | fps: 66.8 | scan velocity 10913 nm/s
time per step (four-pass mode): 0.01 s | fps: 133.6 | scan velocity 21825 nm/s
Resolution @Halpha: 3500
Resolution @OIII: 4587
```

### 3. Anneau WR (NGC 6888) | rouge | C1 x1 (sombre) | multi | v4 (pas à pas) | bande 653.6-659.6 nm | pose 961 s

```
step-scan, order 0, step size: 326.82 nm
OPD max: 0.139 cm
step nb on the longest side: 4242
total step nb: 5302
OPD min: -346431 nm, OPD max: 1386050 nm
time per step (one-pass mode): 0.18 s | fps: 5.5
time per step (two-pass mode): 0.09 s | fps: 11.0
time per step (four-pass mode): 0.05 s | fps: 22.1
Resolution @Halpha: 3500
Resolution @OIII: 4588
```

### 3. Anneau WR (NGC 6888) | rouge | C1 x1 (sombre) | multi | continu x2 | bande 653.6-659.6 nm | pose 961 s

```
(Nyquist step size: 326.8 nm)
Oversampled step size: 163.41 nm
OPD max: 0.139 cm
step nb on the longest side: 8481
total step nb: 10601
OPD min: -346431 nm, OPD max: 1385723 nm
(Nyquist total step nb: 5299)
time per step (one-pass mode): 0.09 s | fps: 11.0 | scan velocity 1803 nm/s
time per step (two-pass mode): 0.05 s | fps: 22.1 | scan velocity 3605 nm/s
time per step (four-pass mode): 0.02 s | fps: 44.1 | scan velocity 7210 nm/s
Resolution @Halpha: 3500
Resolution @OIII: 4587
```

### 4. M33 entier | rouge | SITELLE | SN3 | v4 (pas à pas) | bande 647.0-685.0 nm | pose 23025 s

```
step-scan, order 8, step size: 2838.01 nm
OPD max: 0.198 cm
step nb on the longest side: 700
total step nb: 874
OPD min: -493814 nm, OPD max: 1983772 nm
time per step (one-pass mode): 26.34 s | fps: 0.0
time per step (two-pass mode): 13.17 s | fps: 0.1
time per step (four-pass mode): 6.59 s | fps: 0.2
Resolution @Halpha: 5010
Resolution @OIII: 6567
```

### 4. M33 entier | rouge | THÉSÉE | multi | v4 (pas à pas) | bande 653.6-674.3 nm | pose 38812 s

```
step-scan, order 0, step size: 326.82 nm
OPD max: 0.139 cm
step nb on the longest side: 4242
total step nb: 5302
OPD min: -346431 nm, OPD max: 1386050 nm
time per step (one-pass mode): 7.32 s | fps: 0.1
time per step (two-pass mode): 3.66 s | fps: 0.3
time per step (four-pass mode): 1.83 s | fps: 0.5
Resolution @Halpha: 3500
Resolution @OIII: 4588
```

### 4. M33 entier | rouge | THÉSÉE | multi | continu x2 | bande 653.6-674.3 nm | pose 38812 s

```
(Nyquist step size: 326.8 nm)
Oversampled step size: 163.41 nm
OPD max: 0.139 cm
step nb on the longest side: 8481
total step nb: 10601
OPD min: -346431 nm, OPD max: 1385723 nm
(Nyquist total step nb: 5299)
time per step (one-pass mode): 3.66 s | fps: 0.3 | scan velocity 45 nm/s
time per step (two-pass mode): 1.83 s | fps: 0.5 | scan velocity 89 nm/s
time per step (four-pass mode): 0.92 s | fps: 1.1 | scan velocity 179 nm/s
Resolution @Halpha: 3500
Resolution @OIII: 4587
```

### 4. M33 entier | rouge | C1 x1 (sombre) | multi | v4 (pas à pas) | bande 653.6-674.3 nm | pose 149400 s

```
step-scan, order 0, step size: 326.82 nm
OPD max: 0.139 cm
step nb on the longest side: 4242
total step nb: 5302
OPD min: -346431 nm, OPD max: 1386050 nm
time per step (one-pass mode): 28.18 s | fps: 0.0
time per step (two-pass mode): 14.09 s | fps: 0.1
time per step (four-pass mode): 7.04 s | fps: 0.1
Resolution @Halpha: 3500
Resolution @OIII: 4588
```

### 4. M33 entier | rouge | C1 x1 (sombre) | multi | continu x2 | bande 653.6-674.3 nm | pose 149400 s

```
(Nyquist step size: 326.8 nm)
Oversampled step size: 163.41 nm
OPD max: 0.139 cm
step nb on the longest side: 8481
total step nb: 10601
OPD min: -346431 nm, OPD max: 1385723 nm
(Nyquist total step nb: 5299)
time per step (one-pass mode): 14.09 s | fps: 0.1 | scan velocity 12 nm/s
time per step (two-pass mode): 7.05 s | fps: 0.1 | scan velocity 23 nm/s
time per step (four-pass mode): 3.52 s | fps: 0.3 | scan velocity 46 nm/s
Resolution @Halpha: 3500
Resolution @OIII: 4587
```

### 5. DIG extraplanaire (NGC 891) | rouge | SITELLE | SN3 | v4 (pas à pas) | bande 647.0-685.0 nm | pose 112860 s

```
step-scan, order 8, step size: 2838.01 nm
OPD max: 0.198 cm
step nb on the longest side: 700
total step nb: 874
OPD min: -493814 nm, OPD max: 1983772 nm
time per step (one-pass mode): 129.13 s | fps: 0.0
time per step (two-pass mode): 64.57 s | fps: 0.0
time per step (four-pass mode): 32.28 s | fps: 0.0
Resolution @Halpha: 5010
Resolution @OIII: 6567
```

### 5. DIG extraplanaire (NGC 891) | rouge | THÉSÉE | multi | v4 (pas à pas) | bande 653.6-674.3 nm | pose 227610 s

```
step-scan, order 0, step size: 326.82 nm
OPD max: 0.139 cm
step nb on the longest side: 4242
total step nb: 5302
OPD min: -346431 nm, OPD max: 1386050 nm
time per step (one-pass mode): 42.93 s | fps: 0.0
time per step (two-pass mode): 21.46 s | fps: 0.0
time per step (four-pass mode): 10.73 s | fps: 0.1
Resolution @Halpha: 3500
Resolution @OIII: 4588
```

### 5. DIG extraplanaire (NGC 891) | rouge | THÉSÉE | multi | continu x2 | bande 653.6-674.3 nm | pose 227610 s

```
(Nyquist step size: 326.8 nm)
Oversampled step size: 163.41 nm
OPD max: 0.139 cm
step nb on the longest side: 8481
total step nb: 10601
OPD min: -346431 nm, OPD max: 1385723 nm
(Nyquist total step nb: 5299)
time per step (one-pass mode): 21.47 s | fps: 0.0 | scan velocity 8 nm/s
time per step (two-pass mode): 10.74 s | fps: 0.1 | scan velocity 15 nm/s
time per step (four-pass mode): 5.37 s | fps: 0.2 | scan velocity 30 nm/s
Resolution @Halpha: 3500
Resolution @OIII: 4587
```

### 5. DIG extraplanaire (NGC 891) | rouge | C1 x1 (sombre) | multi | v4 (pas à pas) | bande 653.6-674.3 nm | pose 848600 s

```
step-scan, order 0, step size: 326.82 nm
OPD max: 0.139 cm
step nb on the longest side: 4242
total step nb: 5302
OPD min: -346431 nm, OPD max: 1386050 nm
time per step (one-pass mode): 160.05 s | fps: 0.0
time per step (two-pass mode): 80.03 s | fps: 0.0
time per step (four-pass mode): 40.01 s | fps: 0.0
Resolution @Halpha: 3500
Resolution @OIII: 4588
```

### 5. DIG extraplanaire (NGC 891) | rouge | C1 x1 (sombre) | multi | continu x2 | bande 653.6-674.3 nm | pose 848600 s

```
(Nyquist step size: 326.8 nm)
Oversampled step size: 163.41 nm
OPD max: 0.139 cm
step nb on the longest side: 8481
total step nb: 10601
OPD min: -346431 nm, OPD max: 1385723 nm
(Nyquist total step nb: 5299)
time per step (one-pass mode): 80.05 s | fps: 0.0 | scan velocity 2 nm/s
time per step (two-pass mode): 40.02 s | fps: 0.0 | scan velocity 4 nm/s
time per step (four-pass mode): 20.01 s | fps: 0.0 | scan velocity 8 nm/s
Resolution @Halpha: 3500
Resolution @OIII: 4587
```

### 6. Queues en amas (Virgo) | rouge | SITELLE | SN3 | v4 (pas à pas) | bande 647.0-685.0 nm | pose 534980 s

```
step-scan, order 8, step size: 2838.01 nm
OPD max: 0.198 cm
step nb on the longest side: 700
total step nb: 874
OPD min: -493814 nm, OPD max: 1983772 nm
time per step (one-pass mode): 612.11 s | fps: 0.0
time per step (two-pass mode): 306.05 s | fps: 0.0
time per step (four-pass mode): 153.03 s | fps: 0.0
Resolution @Halpha: 5010
Resolution @OIII: 6567
```

### 6. Queues en amas (Virgo) | rouge | THÉSÉE | multi | v4 (pas à pas) | bande 653.6-659.6 nm | pose 691800 s

```
step-scan, order 0, step size: 326.82 nm
OPD max: 0.139 cm
step nb on the longest side: 4242
total step nb: 5302
OPD min: -346431 nm, OPD max: 1386050 nm
time per step (one-pass mode): 130.48 s | fps: 0.0
time per step (two-pass mode): 65.24 s | fps: 0.0
time per step (four-pass mode): 32.62 s | fps: 0.0
Resolution @Halpha: 3500
Resolution @OIII: 4588
```

### 6. Queues en amas (Virgo) | rouge | THÉSÉE | multi | continu x2 | bande 653.6-659.6 nm | pose 691800 s

```
(Nyquist step size: 326.8 nm)
Oversampled step size: 163.41 nm
OPD max: 0.139 cm
step nb on the longest side: 8481
total step nb: 10601
OPD min: -346431 nm, OPD max: 1385723 nm
(Nyquist total step nb: 5299)
time per step (one-pass mode): 65.26 s | fps: 0.0 | scan velocity 3 nm/s
time per step (two-pass mode): 32.63 s | fps: 0.0 | scan velocity 5 nm/s
time per step (four-pass mode): 16.31 s | fps: 0.1 | scan velocity 10 nm/s
Resolution @Halpha: 3500
Resolution @OIII: 4587
```

### 6. Queues en amas (Virgo) | rouge | C1 x1 (sombre) | multi | v4 (pas à pas) | bande 653.6-659.6 nm | pose 2805300 s

```
step-scan, order 0, step size: 326.82 nm
OPD max: 0.139 cm
step nb on the longest side: 4242
total step nb: 5302
OPD min: -346431 nm, OPD max: 1386050 nm
time per step (one-pass mode): 529.10 s | fps: 0.0
time per step (two-pass mode): 264.55 s | fps: 0.0
time per step (four-pass mode): 132.28 s | fps: 0.0
Resolution @Halpha: 3500
Resolution @OIII: 4588
```

### 6. Queues en amas (Virgo) | rouge | C1 x1 (sombre) | multi | continu x2 | bande 653.6-659.6 nm | pose 2805300 s

```
(Nyquist step size: 326.8 nm)
Oversampled step size: 163.41 nm
OPD max: 0.139 cm
step nb on the longest side: 8481
total step nb: 10601
OPD min: -346431 nm, OPD max: 1385723 nm
(Nyquist total step nb: 5299)
time per step (one-pass mode): 264.63 s | fps: 0.0 | scan velocity 1 nm/s
time per step (two-pass mode): 132.31 s | fps: 0.0 | scan velocity 1 nm/s
time per step (four-pass mode): 66.16 s | fps: 0.0 | scan velocity 2 nm/s
Resolution @Halpha: 3500
Resolution @OIII: 4587
```

### 7. Cygnus Loop, cube vert (chocs) | vert | SITELLE | SN2 | v4 (pas à pas) | bande 482.0-513.0 nm | pose 2616 s

```
step-scan, order 6, step size: 1620.07 nm
OPD max: 0.030 cm
step nb on the longest side: 188
total step nb: 235
OPD min: -76143 nm, OPD max: 302953 nm
time per step (one-pass mode): 11.13 s | fps: 0.1
time per step (two-pass mode): 5.57 s | fps: 0.2
time per step (four-pass mode): 2.78 s | fps: 0.4
Resolution @Halpha: 765
Resolution @OIII: 1003
```

### 7. Cygnus Loop, cube vert (chocs) | vert | THÉSÉE | multi | v4 (pas à pas) | bande 484.8-501.7 nm | pose 7175 s

```
step-scan, order 0, step size: 242.39 nm
OPD max: 0.139 cm
step nb on the longest side: 5719
total step nb: 7148
OPD min: -346382 nm, OPD max: 1386013 nm
time per step (one-pass mode): 1.00 s | fps: 1.0
time per step (two-pass mode): 0.50 s | fps: 2.0
time per step (four-pass mode): 0.25 s | fps: 4.0
Resolution @Halpha: 3500
Resolution @OIII: 4588
```

### 7. Cygnus Loop, cube vert (chocs) | vert | THÉSÉE | multi | continu x2 | bande 484.8-501.7 nm | pose 7175 s

```
(Nyquist step size: 242.4 nm)
Oversampled step size: 121.20 nm
OPD max: 0.139 cm
step nb on the longest side: 11435
total step nb: 14293
OPD min: -346382 nm, OPD max: 1385770 nm
(Nyquist total step nb: 7145)
time per step (one-pass mode): 0.50 s | fps: 2.0 | scan velocity 241 nm/s
time per step (two-pass mode): 0.25 s | fps: 4.0 | scan velocity 483 nm/s
time per step (four-pass mode): 0.13 s | fps: 8.0 | scan velocity 966 nm/s
Resolution @Halpha: 3500
Resolution @OIII: 4587
```

### 7. Cygnus Loop, cube vert (chocs) | vert | C1 x1 (sombre) | multi | v4 (pas à pas) | bande 484.8-501.7 nm | pose 25996 s

```
step-scan, order 0, step size: 242.39 nm
OPD max: 0.139 cm
step nb on the longest side: 5719
total step nb: 7148
OPD min: -346382 nm, OPD max: 1386013 nm
time per step (one-pass mode): 3.64 s | fps: 0.3
time per step (two-pass mode): 1.82 s | fps: 0.5
time per step (four-pass mode): 0.91 s | fps: 1.1
Resolution @Halpha: 3500
Resolution @OIII: 4588
```

### 7. Cygnus Loop, cube vert (chocs) | vert | C1 x1 (sombre) | multi | continu x2 | bande 484.8-501.7 nm | pose 25996 s

```
(Nyquist step size: 242.4 nm)
Oversampled step size: 121.20 nm
OPD max: 0.139 cm
step nb on the longest side: 11435
total step nb: 14293
OPD min: -346382 nm, OPD max: 1385770 nm
(Nyquist total step nb: 7145)
time per step (one-pass mode): 1.82 s | fps: 0.5 | scan velocity 67 nm/s
time per step (two-pass mode): 0.91 s | fps: 1.1 | scan velocity 133 nm/s
time per step (four-pass mode): 0.45 s | fps: 2.2 | scan velocity 267 nm/s
Resolution @Halpha: 3500
Resolution @OIII: 4587
```

### 8. Régions HII de M33, cube vert | vert | SITELLE | SN2 | v4 (pas à pas) | bande 482.0-513.0 nm | pose 6027 s

```
step-scan, order 6, step size: 1620.07 nm
OPD max: 0.030 cm
step nb on the longest side: 188
total step nb: 235
OPD min: -76143 nm, OPD max: 302953 nm
time per step (one-pass mode): 25.65 s | fps: 0.0
time per step (two-pass mode): 12.82 s | fps: 0.1
time per step (four-pass mode): 6.41 s | fps: 0.2
Resolution @Halpha: 765
Resolution @OIII: 1003
```

### 8. Régions HII de M33, cube vert | vert | THÉSÉE | multi | v4 (pas à pas) | bande 485.1-501.4 nm | pose 18246 s

```
step-scan, order 0, step size: 242.56 nm
OPD max: 0.139 cm
step nb on the longest side: 5716
total step nb: 7144
OPD min: -346371 nm, OPD max: 1386212 nm
time per step (one-pass mode): 2.55 s | fps: 0.4
time per step (two-pass mode): 1.28 s | fps: 0.8
time per step (four-pass mode): 0.64 s | fps: 1.6
Resolution @Halpha: 3501
Resolution @OIII: 4589
```

### 8. Régions HII de M33, cube vert | vert | THÉSÉE | multi | continu x2 | bande 485.1-501.4 nm | pose 18246 s

```
(Nyquist step size: 242.6 nm)
Oversampled step size: 121.28 nm
OPD max: 0.139 cm
step nb on the longest side: 11427
total step nb: 14283
OPD min: -346371 nm, OPD max: 1385727 nm
(Nyquist total step nb: 7140)
time per step (one-pass mode): 1.28 s | fps: 0.8 | scan velocity 95 nm/s
time per step (two-pass mode): 0.64 s | fps: 1.6 | scan velocity 190 nm/s
time per step (four-pass mode): 0.32 s | fps: 3.1 | scan velocity 380 nm/s
Resolution @Halpha: 3500
Resolution @OIII: 4587
```

### 8. Régions HII de M33, cube vert | vert | C1 x1 (sombre) | multi | v4 (pas à pas) | bande 485.1-501.4 nm | pose 56541 s

```
step-scan, order 0, step size: 242.56 nm
OPD max: 0.139 cm
step nb on the longest side: 5716
total step nb: 7144
OPD min: -346371 nm, OPD max: 1386212 nm
time per step (one-pass mode): 7.91 s | fps: 0.1
time per step (two-pass mode): 3.96 s | fps: 0.3
time per step (four-pass mode): 1.98 s | fps: 0.5
Resolution @Halpha: 3501
Resolution @OIII: 4589
```

### 8. Régions HII de M33, cube vert | vert | C1 x1 (sombre) | multi | continu x2 | bande 485.1-501.4 nm | pose 56541 s

```
(Nyquist step size: 242.6 nm)
Oversampled step size: 121.28 nm
OPD max: 0.139 cm
step nb on the longest side: 11427
total step nb: 14283
OPD min: -346371 nm, OPD max: 1385727 nm
(Nyquist total step nb: 7140)
time per step (one-pass mode): 3.96 s | fps: 0.3 | scan velocity 31 nm/s
time per step (two-pass mode): 1.98 s | fps: 0.5 | scan velocity 61 nm/s
time per step (four-pass mode): 0.99 s | fps: 1.0 | scan velocity 123 nm/s
Resolution @Halpha: 3500
Resolution @OIII: 4587
```

### 9. W4/W5, cube vert | vert | SITELLE | SN2 | v4 (pas à pas) | bande 482.0-513.0 nm | pose 2288 s

```
step-scan, order 6, step size: 1620.07 nm
OPD max: 0.030 cm
step nb on the longest side: 188
total step nb: 235
OPD min: -76143 nm, OPD max: 302953 nm
time per step (one-pass mode): 9.74 s | fps: 0.1
time per step (two-pass mode): 4.87 s | fps: 0.2
time per step (four-pass mode): 2.43 s | fps: 0.4
Resolution @Halpha: 765
Resolution @OIII: 1003
```

### 9. W4/W5, cube vert | vert | THÉSÉE | multi | v4 (pas à pas) | bande 485.1-501.4 nm | pose 4465 s

```
step-scan, order 0, step size: 242.56 nm
OPD max: 0.139 cm
step nb on the longest side: 5716
total step nb: 7144
OPD min: -346371 nm, OPD max: 1386212 nm
time per step (one-pass mode): 0.63 s | fps: 1.6
time per step (two-pass mode): 0.31 s | fps: 3.2
time per step (four-pass mode): 0.16 s | fps: 6.4
Resolution @Halpha: 3501
Resolution @OIII: 4589
```

### 9. W4/W5, cube vert | vert | THÉSÉE | multi | continu x2 | bande 485.1-501.4 nm | pose 4465 s

```
(Nyquist step size: 242.6 nm)
Oversampled step size: 121.28 nm
OPD max: 0.139 cm
step nb on the longest side: 11427
total step nb: 14283
OPD min: -346371 nm, OPD max: 1385727 nm
(Nyquist total step nb: 7140)
time per step (one-pass mode): 0.31 s | fps: 3.2 | scan velocity 388 nm/s
time per step (two-pass mode): 0.16 s | fps: 6.4 | scan velocity 776 nm/s
time per step (four-pass mode): 0.08 s | fps: 12.8 | scan velocity 1552 nm/s
Resolution @Halpha: 3500
Resolution @OIII: 4587
```

### 9. W4/W5, cube vert | vert | C1 x1 (sombre) | multi | v4 (pas à pas) | bande 485.1-501.4 nm | pose 14754 s

```
step-scan, order 0, step size: 242.56 nm
OPD max: 0.139 cm
step nb on the longest side: 5716
total step nb: 7144
OPD min: -346371 nm, OPD max: 1386212 nm
time per step (one-pass mode): 2.07 s | fps: 0.5
time per step (two-pass mode): 1.03 s | fps: 1.0
time per step (four-pass mode): 0.52 s | fps: 1.9
Resolution @Halpha: 3501
Resolution @OIII: 4589
```

### 9. W4/W5, cube vert | vert | C1 x1 (sombre) | multi | continu x2 | bande 485.1-501.4 nm | pose 14754 s

```
(Nyquist step size: 242.6 nm)
Oversampled step size: 121.28 nm
OPD max: 0.139 cm
step nb on the longest side: 11427
total step nb: 14283
OPD min: -346371 nm, OPD max: 1385727 nm
(Nyquist total step nb: 7140)
time per step (one-pass mode): 1.03 s | fps: 1.0 | scan velocity 117 nm/s
time per step (two-pass mode): 0.52 s | fps: 1.9 | scan velocity 235 nm/s
time per step (four-pass mode): 0.26 s | fps: 3.9 | scan velocity 470 nm/s
Resolution @Halpha: 3500
Resolution @OIII: 4587
```

### 10. PN du halo de M31 (m5007 = 23) (m5007 = 23) | vert | SITELLE | SN2 | v4 (pas à pas) | bande 482.0-513.0 nm | pose 396 s

```
step-scan, order 6, step size: 1620.07 nm
OPD max: 0.030 cm
step nb on the longest side: 188
total step nb: 235
OPD min: -76143 nm, OPD max: 302953 nm
time per step (one-pass mode): 1.68 s | fps: 0.6
time per step (two-pass mode): 0.84 s | fps: 1.2
time per step (four-pass mode): 0.42 s | fps: 2.4
Resolution @Halpha: 765
Resolution @OIII: 1003
```

### 10. PN du halo de M31 (m5007 = 23) (m5007 = 23) | vert | THÉSÉE | multi | v4 (pas à pas) | bande 484.6-501.9 nm | pose 428 s

```
step-scan, order 0, step size: 242.31 nm
OPD max: 0.139 cm
step nb on the longest side: 5721
total step nb: 7151
OPD min: -346508 nm, OPD max: 1386034 nm
time per step (one-pass mode): 0.06 s | fps: 16.7
time per step (two-pass mode): 0.03 s | fps: 33.4
time per step (four-pass mode): 0.01 s | fps: 66.8
Resolution @Halpha: 3500
Resolution @OIII: 4588
```

### 10. PN du halo de M31 (m5007 = 23) (m5007 = 23) | vert | THÉSÉE | multi | continu x2 | bande 484.6-501.9 nm | pose 428 s

```
(Nyquist step size: 242.3 nm)
Oversampled step size: 121.16 nm
OPD max: 0.139 cm
step nb on the longest side: 11438
total step nb: 14297
OPD min: -346387 nm, OPD max: 1385670 nm
(Nyquist total step nb: 7148)
time per step (one-pass mode): 0.03 s | fps: 33.4 | scan velocity 4045 nm/s
time per step (two-pass mode): 0.01 s | fps: 66.8 | scan velocity 8091 nm/s
time per step (four-pass mode): 0.01 s | fps: 133.6 | scan velocity 16181 nm/s
Resolution @Halpha: 3499
Resolution @OIII: 4587
```

### 10. PN du halo de M31 (m5007 = 23) (m5007 = 23) | vert | C1 x1 (sombre) | multi | v4 (pas à pas) | bande 484.6-501.9 nm | pose 848 s

```
step-scan, order 0, step size: 242.31 nm
OPD max: 0.139 cm
step nb on the longest side: 5721
total step nb: 7151
OPD min: -346508 nm, OPD max: 1386034 nm
time per step (one-pass mode): 0.12 s | fps: 8.4
time per step (two-pass mode): 0.06 s | fps: 16.9
time per step (four-pass mode): 0.03 s | fps: 33.7
Resolution @Halpha: 3500
Resolution @OIII: 4588
```

### 10. PN du halo de M31 (m5007 = 23) (m5007 = 23) | vert | C1 x1 (sombre) | multi | continu x2 | bande 484.6-501.9 nm | pose 848 s

```
(Nyquist step size: 242.3 nm)
Oversampled step size: 121.16 nm
OPD max: 0.139 cm
step nb on the longest side: 11438
total step nb: 14297
OPD min: -346387 nm, OPD max: 1385670 nm
(Nyquist total step nb: 7148)
time per step (one-pass mode): 0.06 s | fps: 16.9 | scan velocity 2042 nm/s
time per step (two-pass mode): 0.03 s | fps: 33.7 | scan velocity 4084 nm/s
time per step (four-pass mode): 0.01 s | fps: 67.4 | scan velocity 8168 nm/s
Resolution @Halpha: 3499
Resolution @OIII: 4587
```

### 10. PN du halo de M31 (m5007 = 23.5) (m5007 = 23.5) | vert | SITELLE | SN2 | v4 (pas à pas) | bande 482.0-513.0 nm | pose 643 s

```
step-scan, order 6, step size: 1620.07 nm
OPD max: 0.030 cm
step nb on the longest side: 188
total step nb: 235
OPD min: -76143 nm, OPD max: 302953 nm
time per step (one-pass mode): 2.74 s | fps: 0.4
time per step (two-pass mode): 1.37 s | fps: 0.7
time per step (four-pass mode): 0.68 s | fps: 1.5
Resolution @Halpha: 765
Resolution @OIII: 1003
```

### 10. PN du halo de M31 (m5007 = 23.5) (m5007 = 23.5) | vert | THÉSÉE | multi | v4 (pas à pas) | bande 484.6-501.9 nm | pose 638 s

```
step-scan, order 0, step size: 242.31 nm
OPD max: 0.139 cm
step nb on the longest side: 5721
total step nb: 7151
OPD min: -346508 nm, OPD max: 1386034 nm
time per step (one-pass mode): 0.09 s | fps: 11.2
time per step (two-pass mode): 0.04 s | fps: 22.4
time per step (four-pass mode): 0.02 s | fps: 44.8
Resolution @Halpha: 3500
Resolution @OIII: 4588
```

### 10. PN du halo de M31 (m5007 = 23.5) (m5007 = 23.5) | vert | THÉSÉE | multi | continu x2 | bande 484.6-501.9 nm | pose 638 s

```
(Nyquist step size: 242.3 nm)
Oversampled step size: 121.16 nm
OPD max: 0.139 cm
step nb on the longest side: 11438
total step nb: 14297
OPD min: -346387 nm, OPD max: 1385670 nm
(Nyquist total step nb: 7148)
time per step (one-pass mode): 0.04 s | fps: 22.4 | scan velocity 2714 nm/s
time per step (two-pass mode): 0.02 s | fps: 44.8 | scan velocity 5427 nm/s
time per step (four-pass mode): 0.01 s | fps: 89.6 | scan velocity 10854 nm/s
Resolution @Halpha: 3499
Resolution @OIII: 4587
```

### 10. PN du halo de M31 (m5007 = 23.5) (m5007 = 23.5) | vert | C1 x1 (sombre) | multi | v4 (pas à pas) | bande 484.6-501.9 nm | pose 1842 s

```
step-scan, order 0, step size: 242.31 nm
OPD max: 0.139 cm
step nb on the longest side: 5721
total step nb: 7151
OPD min: -346508 nm, OPD max: 1386034 nm
time per step (one-pass mode): 0.26 s | fps: 3.9
time per step (two-pass mode): 0.13 s | fps: 7.8
time per step (four-pass mode): 0.06 s | fps: 15.5
Resolution @Halpha: 3500
Resolution @OIII: 4588
```

### 10. PN du halo de M31 (m5007 = 23.5) (m5007 = 23.5) | vert | C1 x1 (sombre) | multi | continu x2 | bande 484.6-501.9 nm | pose 1842 s

```
(Nyquist step size: 242.3 nm)
Oversampled step size: 121.16 nm
OPD max: 0.139 cm
step nb on the longest side: 11438
total step nb: 14297
OPD min: -346387 nm, OPD max: 1385670 nm
(Nyquist total step nb: 7148)
time per step (one-pass mode): 0.13 s | fps: 7.8 | scan velocity 940 nm/s
time per step (two-pass mode): 0.06 s | fps: 15.5 | scan velocity 1880 nm/s
time per step (four-pass mode): 0.03 s | fps: 31.0 | scan velocity 3760 nm/s
Resolution @Halpha: 3499
Resolution @OIII: 4587
```

### 10. PN du halo de M31 (m5007 = 24) (m5007 = 24) | vert | SITELLE | SN2 | v4 (pas à pas) | bande 482.0-513.0 nm | pose 1062 s

```
step-scan, order 6, step size: 1620.07 nm
OPD max: 0.030 cm
step nb on the longest side: 188
total step nb: 235
OPD min: -76143 nm, OPD max: 302953 nm
time per step (one-pass mode): 4.52 s | fps: 0.2
time per step (two-pass mode): 2.26 s | fps: 0.4
time per step (four-pass mode): 1.13 s | fps: 0.9
Resolution @Halpha: 765
Resolution @OIII: 1003
```

### 10. PN du halo de M31 (m5007 = 24) (m5007 = 24) | vert | THÉSÉE | multi | v4 (pas à pas) | bande 484.6-501.9 nm | pose 1497 s

```
step-scan, order 0, step size: 242.31 nm
OPD max: 0.139 cm
step nb on the longest side: 5721
total step nb: 7151
OPD min: -346508 nm, OPD max: 1386034 nm
time per step (one-pass mode): 0.21 s | fps: 4.8
time per step (two-pass mode): 0.10 s | fps: 9.6
time per step (four-pass mode): 0.05 s | fps: 19.1
Resolution @Halpha: 3500
Resolution @OIII: 4588
```

### 10. PN du halo de M31 (m5007 = 24) (m5007 = 24) | vert | THÉSÉE | multi | continu x2 | bande 484.6-501.9 nm | pose 1497 s

```
(Nyquist step size: 242.3 nm)
Oversampled step size: 121.16 nm
OPD max: 0.139 cm
step nb on the longest side: 11438
total step nb: 14297
OPD min: -346387 nm, OPD max: 1385670 nm
(Nyquist total step nb: 7148)
time per step (one-pass mode): 0.10 s | fps: 9.6 | scan velocity 1157 nm/s
time per step (two-pass mode): 0.05 s | fps: 19.1 | scan velocity 2315 nm/s
time per step (four-pass mode): 0.03 s | fps: 38.2 | scan velocity 4630 nm/s
Resolution @Halpha: 3499
Resolution @OIII: 4587
```

### 10. PN du halo de M31 (m5007 = 24) (m5007 = 24) | vert | C1 x1 (sombre) | multi | v4 (pas à pas) | bande 484.6-501.9 nm | pose 4182 s

```
step-scan, order 0, step size: 242.31 nm
OPD max: 0.139 cm
step nb on the longest side: 5721
total step nb: 7151
OPD min: -346508 nm, OPD max: 1386034 nm
time per step (one-pass mode): 0.58 s | fps: 1.7
time per step (two-pass mode): 0.29 s | fps: 3.4
time per step (four-pass mode): 0.15 s | fps: 6.8
Resolution @Halpha: 3500
Resolution @OIII: 4588
```

### 10. PN du halo de M31 (m5007 = 24) (m5007 = 24) | vert | C1 x1 (sombre) | multi | continu x2 | bande 484.6-501.9 nm | pose 4182 s

```
(Nyquist step size: 242.3 nm)
Oversampled step size: 121.16 nm
OPD max: 0.139 cm
step nb on the longest side: 11438
total step nb: 14297
OPD min: -346387 nm, OPD max: 1385670 nm
(Nyquist total step nb: 7148)
time per step (one-pass mode): 0.29 s | fps: 3.4 | scan velocity 414 nm/s
time per step (two-pass mode): 0.15 s | fps: 6.8 | scan velocity 828 nm/s
time per step (four-pass mode): 0.07 s | fps: 13.7 | scan velocity 1657 nm/s
Resolution @Halpha: 3499
Resolution @OIII: 4587
```

### 10. PN du halo de M31 (m5007 = 24.5) (m5007 = 24.5) | vert | SITELLE | SN2 | v4 (pas à pas) | bande 482.0-513.0 nm | pose 1793 s

```
step-scan, order 6, step size: 1620.07 nm
OPD max: 0.030 cm
step nb on the longest side: 188
total step nb: 235
OPD min: -76143 nm, OPD max: 302953 nm
time per step (one-pass mode): 7.63 s | fps: 0.1
time per step (two-pass mode): 3.82 s | fps: 0.3
time per step (four-pass mode): 1.91 s | fps: 0.5
Resolution @Halpha: 765
Resolution @OIII: 1003
```

### 10. PN du halo de M31 (m5007 = 24.5) (m5007 = 24.5) | vert | THÉSÉE | multi | v4 (pas à pas) | bande 484.6-501.9 nm | pose 3613 s

```
step-scan, order 0, step size: 242.31 nm
OPD max: 0.139 cm
step nb on the longest side: 5721
total step nb: 7151
OPD min: -346508 nm, OPD max: 1386034 nm
time per step (one-pass mode): 0.51 s | fps: 2.0
time per step (two-pass mode): 0.25 s | fps: 4.0
time per step (four-pass mode): 0.13 s | fps: 7.9
Resolution @Halpha: 3500
Resolution @OIII: 4588
```

### 10. PN du halo de M31 (m5007 = 24.5) (m5007 = 24.5) | vert | THÉSÉE | multi | continu x2 | bande 484.6-501.9 nm | pose 3613 s

```
(Nyquist step size: 242.3 nm)
Oversampled step size: 121.16 nm
OPD max: 0.139 cm
step nb on the longest side: 11438
total step nb: 14297
OPD min: -346387 nm, OPD max: 1385670 nm
(Nyquist total step nb: 7148)
time per step (one-pass mode): 0.25 s | fps: 4.0 | scan velocity 479 nm/s
time per step (two-pass mode): 0.13 s | fps: 7.9 | scan velocity 959 nm/s
time per step (four-pass mode): 0.06 s | fps: 15.8 | scan velocity 1918 nm/s
Resolution @Halpha: 3499
Resolution @OIII: 4587
```

### 10. PN du halo de M31 (m5007 = 24.5) (m5007 = 24.5) | vert | C1 x1 (sombre) | multi | v4 (pas à pas) | bande 484.6-501.9 nm | pose 9787 s

```
step-scan, order 0, step size: 242.31 nm
OPD max: 0.139 cm
step nb on the longest side: 5721
total step nb: 7151
OPD min: -346508 nm, OPD max: 1386034 nm
time per step (one-pass mode): 1.37 s | fps: 0.7
time per step (two-pass mode): 0.68 s | fps: 1.5
time per step (four-pass mode): 0.34 s | fps: 2.9
Resolution @Halpha: 3500
Resolution @OIII: 4588
```

### 10. PN du halo de M31 (m5007 = 24.5) (m5007 = 24.5) | vert | C1 x1 (sombre) | multi | continu x2 | bande 484.6-501.9 nm | pose 9787 s

```
(Nyquist step size: 242.3 nm)
Oversampled step size: 121.16 nm
OPD max: 0.139 cm
step nb on the longest side: 11438
total step nb: 14297
OPD min: -346387 nm, OPD max: 1385670 nm
(Nyquist total step nb: 7148)
time per step (one-pass mode): 0.68 s | fps: 1.5 | scan velocity 177 nm/s
time per step (two-pass mode): 0.34 s | fps: 2.9 | scan velocity 354 nm/s
time per step (four-pass mode): 0.17 s | fps: 5.8 | scan velocity 708 nm/s
Resolution @Halpha: 3499
Resolution @OIII: 4587
```

### 10. PN du halo de M31 (m5007 = 25) (m5007 = 25) | vert | SITELLE | SN2 | v4 (pas à pas) | bande 482.0-513.0 nm | pose 3139 s

```
step-scan, order 6, step size: 1620.07 nm
OPD max: 0.030 cm
step nb on the longest side: 188
total step nb: 235
OPD min: -76143 nm, OPD max: 302953 nm
time per step (one-pass mode): 13.36 s | fps: 0.1
time per step (two-pass mode): 6.68 s | fps: 0.1
time per step (four-pass mode): 3.34 s | fps: 0.3
Resolution @Halpha: 765
Resolution @OIII: 1003
```

### 10. PN du halo de M31 (m5007 = 25) (m5007 = 25) | vert | THÉSÉE | multi | v4 (pas à pas) | bande 484.6-501.9 nm | pose 8874 s

```
step-scan, order 0, step size: 242.31 nm
OPD max: 0.139 cm
step nb on the longest side: 5721
total step nb: 7151
OPD min: -346508 nm, OPD max: 1386034 nm
time per step (one-pass mode): 1.24 s | fps: 0.8
time per step (two-pass mode): 0.62 s | fps: 1.6
time per step (four-pass mode): 0.31 s | fps: 3.2
Resolution @Halpha: 3500
Resolution @OIII: 4588
```

### 10. PN du halo de M31 (m5007 = 25) (m5007 = 25) | vert | THÉSÉE | multi | continu x2 | bande 484.6-501.9 nm | pose 8874 s

```
(Nyquist step size: 242.3 nm)
Oversampled step size: 121.16 nm
OPD max: 0.139 cm
step nb on the longest side: 11438
total step nb: 14297
OPD min: -346387 nm, OPD max: 1385670 nm
(Nyquist total step nb: 7148)
time per step (one-pass mode): 0.62 s | fps: 1.6 | scan velocity 195 nm/s
time per step (two-pass mode): 0.31 s | fps: 3.2 | scan velocity 390 nm/s
time per step (four-pass mode): 0.16 s | fps: 6.4 | scan velocity 781 nm/s
Resolution @Halpha: 3499
Resolution @OIII: 4587
```

### 10. PN du halo de M31 (m5007 = 25) (m5007 = 25) | vert | C1 x1 (sombre) | multi | v4 (pas à pas) | bande 484.6-501.9 nm | pose 23434 s

```
step-scan, order 0, step size: 242.31 nm
OPD max: 0.139 cm
step nb on the longest side: 5721
total step nb: 7151
OPD min: -346508 nm, OPD max: 1386034 nm
time per step (one-pass mode): 3.28 s | fps: 0.3
time per step (two-pass mode): 1.64 s | fps: 0.6
time per step (four-pass mode): 0.82 s | fps: 1.2
Resolution @Halpha: 3500
Resolution @OIII: 4588
```

### 10. PN du halo de M31 (m5007 = 25) (m5007 = 25) | vert | C1 x1 (sombre) | multi | continu x2 | bande 484.6-501.9 nm | pose 23434 s

```
(Nyquist step size: 242.3 nm)
Oversampled step size: 121.16 nm
OPD max: 0.139 cm
step nb on the longest side: 11438
total step nb: 14297
OPD min: -346387 nm, OPD max: 1385670 nm
(Nyquist total step nb: 7148)
time per step (one-pass mode): 1.64 s | fps: 0.6 | scan velocity 74 nm/s
time per step (two-pass mode): 0.82 s | fps: 1.2 | scan velocity 148 nm/s
time per step (four-pass mode): 0.41 s | fps: 2.4 | scan velocity 296 nm/s
Resolution @Halpha: 3499
Resolution @OIII: 4587
```

### 10. PN du halo de M31 (m5007 = 25.5) (m5007 = 25.5) | vert | SITELLE | SN2 | v4 (pas à pas) | bande 482.0-513.0 nm | pose 5782 s

```
step-scan, order 6, step size: 1620.07 nm
OPD max: 0.030 cm
step nb on the longest side: 188
total step nb: 235
OPD min: -76143 nm, OPD max: 302953 nm
time per step (one-pass mode): 24.60 s | fps: 0.0
time per step (two-pass mode): 12.30 s | fps: 0.1
time per step (four-pass mode): 6.15 s | fps: 0.2
Resolution @Halpha: 765
Resolution @OIII: 1003
```

### 10. PN du halo de M31 (m5007 = 25.5) (m5007 = 25.5) | vert | THÉSÉE | multi | v4 (pas à pas) | bande 484.6-501.9 nm | pose 21873 s

```
step-scan, order 0, step size: 242.31 nm
OPD max: 0.139 cm
step nb on the longest side: 5721
total step nb: 7151
OPD min: -346508 nm, OPD max: 1386034 nm
time per step (one-pass mode): 3.06 s | fps: 0.3
time per step (two-pass mode): 1.53 s | fps: 0.7
time per step (four-pass mode): 0.76 s | fps: 1.3
Resolution @Halpha: 3500
Resolution @OIII: 4588
```

### 10. PN du halo de M31 (m5007 = 25.5) (m5007 = 25.5) | vert | THÉSÉE | multi | continu x2 | bande 484.6-501.9 nm | pose 21873 s

```
(Nyquist step size: 242.3 nm)
Oversampled step size: 121.16 nm
OPD max: 0.139 cm
step nb on the longest side: 11438
total step nb: 14297
OPD min: -346387 nm, OPD max: 1385670 nm
(Nyquist total step nb: 7148)
time per step (one-pass mode): 1.53 s | fps: 0.7 | scan velocity 79 nm/s
time per step (two-pass mode): 0.76 s | fps: 1.3 | scan velocity 158 nm/s
time per step (four-pass mode): 0.38 s | fps: 2.6 | scan velocity 317 nm/s
Resolution @Halpha: 3499
Resolution @OIII: 4587
```

### 10. PN du halo de M31 (m5007 = 25.5) (m5007 = 25.5) | vert | C1 x1 (sombre) | multi | v4 (pas à pas) | bande 484.6-501.9 nm | pose 57028 s

```
step-scan, order 0, step size: 242.31 nm
OPD max: 0.139 cm
step nb on the longest side: 5721
total step nb: 7151
OPD min: -346508 nm, OPD max: 1386034 nm
time per step (one-pass mode): 7.97 s | fps: 0.1
time per step (two-pass mode): 3.99 s | fps: 0.3
time per step (four-pass mode): 1.99 s | fps: 0.5
Resolution @Halpha: 3500
Resolution @OIII: 4588
```

### 10. PN du halo de M31 (m5007 = 25.5) (m5007 = 25.5) | vert | C1 x1 (sombre) | multi | continu x2 | bande 484.6-501.9 nm | pose 57028 s

```
(Nyquist step size: 242.3 nm)
Oversampled step size: 121.16 nm
OPD max: 0.139 cm
step nb on the longest side: 11438
total step nb: 14297
OPD min: -346387 nm, OPD max: 1385670 nm
(Nyquist total step nb: 7148)
time per step (one-pass mode): 3.99 s | fps: 0.3 | scan velocity 30 nm/s
time per step (two-pass mode): 1.99 s | fps: 0.5 | scan velocity 61 nm/s
time per step (four-pass mode): 1.00 s | fps: 1.0 | scan velocity 121 nm/s
Resolution @Halpha: 3499
Resolution @OIII: 4587
```

### 10. PN du halo de M31 (m5007 = 26) (m5007 = 26) | vert | SITELLE | SN2 | v4 (pas à pas) | bande 482.0-513.0 nm | pose 11421 s

```
step-scan, order 6, step size: 1620.07 nm
OPD max: 0.030 cm
step nb on the longest side: 188
total step nb: 235
OPD min: -76143 nm, OPD max: 302953 nm
time per step (one-pass mode): 48.60 s | fps: 0.0
time per step (two-pass mode): 24.30 s | fps: 0.0
time per step (four-pass mode): 12.15 s | fps: 0.1
Resolution @Halpha: 765
Resolution @OIII: 1003
```

### 10. PN du halo de M31 (m5007 = 26) (m5007 = 26) | vert | THÉSÉE | multi | v4 (pas à pas) | bande 484.6-501.9 nm | pose 54440 s

```
step-scan, order 0, step size: 242.31 nm
OPD max: 0.139 cm
step nb on the longest side: 5721
total step nb: 7151
OPD min: -346508 nm, OPD max: 1386034 nm
time per step (one-pass mode): 7.61 s | fps: 0.1
time per step (two-pass mode): 3.81 s | fps: 0.3
time per step (four-pass mode): 1.90 s | fps: 0.5
Resolution @Halpha: 3500
Resolution @OIII: 4588
```

### 10. PN du halo de M31 (m5007 = 26) (m5007 = 26) | vert | THÉSÉE | multi | continu x2 | bande 484.6-501.9 nm | pose 54440 s

```
(Nyquist step size: 242.3 nm)
Oversampled step size: 121.16 nm
OPD max: 0.139 cm
step nb on the longest side: 11438
total step nb: 14297
OPD min: -346387 nm, OPD max: 1385670 nm
(Nyquist total step nb: 7148)
time per step (one-pass mode): 3.81 s | fps: 0.3 | scan velocity 32 nm/s
time per step (two-pass mode): 1.90 s | fps: 0.5 | scan velocity 64 nm/s
time per step (four-pass mode): 0.95 s | fps: 1.1 | scan velocity 127 nm/s
Resolution @Halpha: 3499
Resolution @OIII: 4587
```

### 10. PN du halo de M31 (m5007 = 26) (m5007 = 26) | vert | C1 x1 (sombre) | multi | v4 (pas à pas) | bande 484.6-501.9 nm | pose 140360 s

```
step-scan, order 0, step size: 242.31 nm
OPD max: 0.139 cm
step nb on the longest side: 5721
total step nb: 7151
OPD min: -346508 nm, OPD max: 1386034 nm
time per step (one-pass mode): 19.63 s | fps: 0.1
time per step (two-pass mode): 9.81 s | fps: 0.1
time per step (four-pass mode): 4.91 s | fps: 0.2
Resolution @Halpha: 3500
Resolution @OIII: 4588
```

### 10. PN du halo de M31 (m5007 = 26) (m5007 = 26) | vert | C1 x1 (sombre) | multi | continu x2 | bande 484.6-501.9 nm | pose 140360 s

```
(Nyquist step size: 242.3 nm)
Oversampled step size: 121.16 nm
OPD max: 0.139 cm
step nb on the longest side: 11438
total step nb: 14297
OPD min: -346387 nm, OPD max: 1385670 nm
(Nyquist total step nb: 7148)
time per step (one-pass mode): 9.82 s | fps: 0.1 | scan velocity 12 nm/s
time per step (two-pass mode): 4.91 s | fps: 0.2 | scan velocity 25 nm/s
time per step (four-pass mode): 2.45 s | fps: 0.4 | scan velocity 49 nm/s
Resolution @Halpha: 3499
Resolution @OIII: 4587
```

