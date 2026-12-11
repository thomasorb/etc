"""Exemple d'utilisation de Simulation, le point d'entrée de l'ETC.

    python examples/exemple_simulation.py         (depuis la racine du dépôt, env orb3 pour la partie ORB)
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import matplotlib.pyplot as plt
from etc.simulation import Simulation, list_presets

print("préréglages :", list_presets())

# THÉSÉE, préréglage par défaut, 3 h de pose sur une région HII (Hα = 1e-15)
sim = Simulation("thesee", seed=1)
spec = sim.run()
sim.summary()
sim.plot()

# mêmes paramètres, changés à la volée
for kw in ({"detector": "em", "exposure_h": 5}, {"config": "thesee_stepscan"}, {"config": "sitelle"}):
    s = Simulation(**{"config": "thesee", "seed": 1, **kw})
    s.run()
    print(kw, "→ SNR Hα =", round(s.snr["Halpha"], 1), "; durée totale",
          round(s.results["timing"]["clock_h"], 2), "h")

# vers ORB / ORCS
try:
    orb_spec = spec.convert_to_orb()
    print(type(orb_spec))
    print(sim.fit_orb(["Halpha", "[NII]6583", "[SII]6717", "[SII]6731"]))
except ImportError as e:
    print("ORB absent :", e)

plt.show()
