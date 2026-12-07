#!/usr/bin/env python3
"""Tip lateral displacement of every station over its LONGEST available record.

    histories/<tag>.npz     t [s], uy [m], source (str)

series/*.npz stops where the records stood when it was extracted; two of the
category-2 runs have gone further since, and their full tip record from t = 0
exists only as the CSV the solver post-processing wrote next to the case:

    UP5    series/ to 36.9 s   CSV to 53.3 s
    UP15   series/ to 35.5 s   CSV to 43.0 s

(shapes/UP5.npz is no help here: the long UP5 case is a continuation, so its
pickle starts at t = 43.5 s.)  Every other station is taken from series/, which
already holds its whole record -- UP30 there runs to 40 s.

The histories are thinned to DT_OUT: the fastest response is 1.7 Hz, so 1 ms is
still ~600 points per cycle and keeps the files small.
"""
import sys as _sys, pathlib as _pl  # repository root on sys.path, for paths.py
if "paths" not in _sys.modules:
    _sys.path.insert(0, str(next(_q for _q in _pl.Path(__file__).resolve().parents if (_q / "paths.py").is_file())))
from paths import P  # noqa: E402
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "histories")
SER = os.path.join(HERE, "series")
TUREK = P("/media/iman/data/coconut/examples/turek")
DT_OUT = 1e-3

CSV = {
    "UP5":  f"{TUREK}/tip_displacement_t03d_UP5.csv",
    "UP15": f"{TUREK}/tip_displacement_t03d_UP15.csv",
}
SERIES = {
    "UP25": "c2_UP25", "UP30": "c2_UP30", "UP35": "c2_UP35",
    "UP50": "c2_UP50", "UP70": "c2_UP70", "UP90": "c2_UP90", "UP100": "c2_UP100",
    "t01d": "c1_t01d", "t02d": "c1_t02d",
}


def thin(t, y):
    step = max(1, int(round(DT_OUT / np.median(np.diff(t)))))
    return t[::step], y[::step]


os.makedirs(OUT, exist_ok=True)
for tag, path in CSV.items():
    a = np.loadtxt(path, delimiter=",", skiprows=1, usecols=(1, 3))
    t, y = thin(np.r_[0.0, a[:, 0]], np.r_[0.0, a[:, 1]])
    np.savez(os.path.join(OUT, f"{tag}.npz"), t=t, uy=y, source=path)
    print(f"{tag:6s} {t[0]:5.1f}-{t[-1]:5.1f} s  {len(t):6d} pts  {path}")
for tag, name in SERIES.items():
    d = np.load(os.path.join(SER, f"{name}.npz"))
    t, y = thin(d["t_tip"], d["uy"])
    src = os.path.join(SER, f"{name}.npz")
    np.savez(os.path.join(OUT, f"{tag}.npz"), t=t, uy=y, source=src)
    print(f"{tag:6s} {t[0]:5.1f}-{t[-1]:5.1f} s  {len(t):6d} pts  {src}")
