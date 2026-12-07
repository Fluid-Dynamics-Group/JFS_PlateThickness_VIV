#!/usr/bin/env python3
"""Tip (point A) displacement and cylinder+flag forces of the Turek-Hron FSI2 run
(run_L1_base_meshconv_archive: 20 969 cells, dt = 0.002 s, Re = 100) -> fsi2_run.npz.
Forces are per unit depth (divided by the 0.01 m mesh span)."""
import sys as _sys, pathlib as _pl  # repository root on sys.path, for paths.py
if "paths" not in _sys.modules:
    _sys.path.insert(0, str(next(_q for _q in _pl.Path(__file__).resolve().parents if (_q / "paths.py").is_file())))
from paths import P  # noqa: E402
import os, sys
sys.path.insert(0, P("/media/iman/data/coconut/examples/turek/mesh_convergence_02D"))
import numpy as np
import load

RUN = P("/media/iman/data/coconut/examples/turek/mesh_convergence_02D/run_L1_base_meshconv_archive")
SPAN = 0.01
t, ux, uy, dt, ts0 = load.tip(RUN)
rows = []
f = os.path.join(RUN, "CFD/postProcessing/forces/0.000/forces.dat")
for ln in open(f):
    if ln.startswith("#") or not ln.strip():
        continue
    v = [float(x) for x in ln.replace("(", " ").replace(")", " ").split()]
    rows.append((v[0], v[1] + v[4], v[2] + v[5]))
a = np.array(rows)
a = a[np.argsort(a[:, 0])]
_, i = np.unique(a[:, 0], return_index=True)
a = a[i]
np.savez(os.path.join(os.path.dirname(os.path.abspath(__file__)), "fsi2_run.npz"),
         t=t, ux=ux, uy=uy, tf=a[:, 0], drag=a[:, 1] / SPAN, lift=a[:, 2] / SPAN)
print("tip", t[0], t[-1], len(t), "forces", a[0, 0], a[-1, 0], len(a))
