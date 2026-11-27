# Figure 1 de la candidature (programme iFTS)

Depuis la racine du dépôt :

    python -m figure_candidature.run_cases    # ETC -> rho_cases.csv (~15 s)
    python -m figure_candidature.make_figure  # figure1.{svg,pdf,png}
    python -m figure_candidature.make_table   # tableau_cas.{csv,tex}

- `cases.py` : cas scientifiques (Q1–Q3 du 3 pages + Crabe), iFTS, scénarios de débit.
- `instruments_reference.csv` : paramètres des instruments et leurs sources.
- `legendes.tex` : `\legendeLongue` (dossiers) et `\legendeCourte` (3 pages).

rho = SNR_iFTS / SNR_IFU à même télescope, même pose, même élément, même R.
Région de la figure : (F·rho^a, r/rho^(1-a)), 0 ≤ a ≤ 1, de rho_min à rho_max.
