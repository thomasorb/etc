"""
Importe les courbes de transmission de SITELLE depuis ORB vers etc/data/sitelle/.

    python scripts/import_orb_curves.py /chemin/vers/orb/orb/data

Nécessite h5py (env orb3). Les fichiers ORB ont un axe en cm-1 ('axis') et
une colonne 'vector' ou 'data'. On écrit des CSV (lambda_nm, valeur), triés
par longueur d'onde croissante, avec la source en commentaire.
"""
import subprocess
import sys
from pathlib import Path

import h5py
import numpy as np

SRC = Path(sys.argv[1] if len(sys.argv) > 1 else
           "/home/thomas/Astro/Python/ORB/Orb/orb/data")
OUT = Path(__file__).resolve().parents[1] / "etc" / "data" / "sitelle"
OUT.mkdir(parents=True, exist_ok=True)

FILES = {
    "mirror_CFHT": ("CFHT.mir_trans.hdf5", "réflectivité d'UN miroir du CFHT (ORB l'élève au carré)"),
    "4RT": ("SITELLE.4RT.hdf5", "4RT de la séparatrice, base de l'efficacité de modulation"),
    "QE_cam1": ("SITELLE.cam1.QE.hdf5", "efficacité quantique caméra 1"),
    "QE_cam2": ("SITELLE.cam2.QE.hdf5", "efficacité quantique caméra 2"),
    "atm_ext_MAUNA_KEA": ("MAUNA_KEA.atm_ext.hdf5", "extinction atmosphérique (mag/masse d'air)"),
}
for f in ("SN1", "SN2", "SN3", "C1", "C2", "C3", "C4"):
    FILES[f"optics_{f}"] = (f"optics_{f}.hdf5", f"transmission de l'optique de SITELLE, filtre {f}")
    FILES[f"filter_{f}"] = (f"filter_{f}.hdf5", f"transmission du filtre {f}")

try:
    rev = subprocess.run(["git", "-C", str(SRC), "log", "-1", "--format=%h %cd"],
                         capture_output=True, text=True).stdout.strip()
except Exception:
    rev = "inconnu"

for name, (fname, desc) in FILES.items():
    with h5py.File(SRC / fname, "r") as h:
        cm1 = np.asarray(h["axis"][()], float)
        val = np.asarray(h["vector" if "vector" in h else "data"][()], float)
        attrs = {k: str(v) for k, v in h.attrs.items()}
    nm = 1e7 / cm1
    order = np.argsort(nm)
    head = [f"# {desc}", f"# source : ORB {SRC / fname} (commit {rev})"]
    head += [f"# attr {k} = {v}" for k, v in attrs.items() if k not in ("program",)]
    head.append("lambda_nm,value")
    with open(OUT / f"{name}.csv", "w") as fh:
        fh.write("\n".join(head) + "\n")
        for l, v in zip(nm[order], val[order]):
            fh.write(f"{l:.5f},{v:.6g}\n")
    print(f"{name:22s} {nm.min():7.1f}-{nm.max():7.1f} nm  {len(nm)} points")
