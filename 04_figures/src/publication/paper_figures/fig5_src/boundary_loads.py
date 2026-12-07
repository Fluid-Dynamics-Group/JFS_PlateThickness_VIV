#!/usr/bin/env python3
"""C_D,rms and C_L,rms of the pronghorn_boundary runs, h/D = 0.5 / 0.6 / 0.7 / 0.775.

Same definition as the h/D = 0.3 row of fig_flexible_summary
(flexible_final/extract_flexible.py, whose force_history() and lowpass() are
used here): pressure + viscous force of the whole body, C = 2F/(rho U^2 D b),
20 Hz zero-phase low-pass, std over the last 5 s and never before the release
at t = 4 s.  Where a case exists in more than one directory the longest record
is used.  Output: data/boundary_loads.csv (read by make_fig5_stability_flex.py).
"""
import sys as _sys, pathlib as _pl  # repository root on sys.path, for paths.py
if "paths" not in _sys.modules:
    _sys.path.insert(0, str(next(_q for _q in _pl.Path(__file__).resolve().parents if (_q / "paths.py").is_file())))
from paths import P  # noqa: E402
import csv
import glob
import os
import re
import sys

import numpy as np

sys.path.insert(0, P("/home/iman/publication/flexible_final"))
import extract_flexible as ef                      # noqa: E402

PB = P("/media/iman/Expansion/ubuntu_system/pronghorn_boundary")
ROWS = ("0p50", "0p60", "0p70", "0p775")
HERE = os.path.dirname(os.path.abspath(__file__))

found = {}
DIRS = (glob.glob(f"{PB}/cases/h*_UP*") + glob.glob(f"{PB}/new_cases_done/h*_UP*")
        + glob.glob(f"{PB}/cluster_logs/h*_UP*")      # copies of the cluster runs
        + [P("/media/iman/data/local_runs/h0p70_UP10")]
        + glob.glob(P("/home/iman/pb_forces/h*_UP*")))   # cluster finals, 2026-10-25
for d in sorted(DIRS):
    m = re.match(r"h(0p\d+)_UP(\d+(?:p\d+)?)(_local_rerun)?$", os.path.basename(d))
    if not m or m.group(1) not in ROWS or not os.path.isdir(d):
        continue
    fr = ef.force_history(d)
    if fr is None:
        print("no forces:", d, flush=True)
        continue
    key = (float(m.group(1).replace("p", ".")), float(m.group(2).replace("p", ".")))
    print(f"{d}: t_end = {fr[0][-1]:.2f}", flush=True)
    if key not in found or fr[0][-1] > found[key][1][0][-1]:
        found[key] = (d, fr)

with open(os.path.join(HERE, "data", "boundary_loads.csv"), "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["hD", "Up", "t_end", "win_t0", "CD_mean", "CD_rms", "CL_rms", "dir"])
    for (h, up), (d, (t, cd, cl)) in sorted(found.items()):
        cd, cl = ef.lowpass(t, cd), ef.lowpass(t, cl)
        t0 = max(ef.T_RELEASE, t[-1] - ef.WIN)
        k = t >= t0
        row = [h, up, round(t[-1], 3), round(t0, 3), np.mean(cd[k]), np.std(cd[k]),
               np.std(cl[k]), d]
        w.writerow(row)
        print(f"h/D {h:<5} U* {up:<4g} t_end {t[-1]:6.2f}  CD_rms {row[5]:.4g}  "
              f"CL_rms {row[6]:.4g}", flush=True)
