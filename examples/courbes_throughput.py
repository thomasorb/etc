"""Courbes de transmission de THÉSÉE (préréglage de Simulation) et de SITELLE (courbes d'ORB).

    python examples/courbes_throughput.py [sortie.png]       (défaut : courbes_throughput.png)

THÉSÉE : chaque courbe de instrument.curves (télescope, optique, QE), le filtre, le total et le total × EM(λ).
SITELLE : courbes d'ORB du filtre SN3 (télescope, optique, filtre, QE, 2 caméras) et t × EM.
"""
import sys

import numpy as np
import astropy.units as u
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from etc.simulation import Simulation
from etc import sitelle

fig, ax = plt.subplots(1, 2, figsize=(13, 4.5))
Simulation("thesee").plot_throughput(ax=ax[0])
sitelle.transmission("SN3", np.linspace(640, 690, 800) * u.nm, include_atmosphere=False,
                     plot=True, include_me=True, ax=ax[1])
ax[1].set_title("SITELLE SN3 (ORB), sans atmosphère")
fig.tight_layout()
out = sys.argv[1] if len(sys.argv) > 1 else "courbes_throughput.png"
fig.savefig(out, dpi=150)
print("->", out)
