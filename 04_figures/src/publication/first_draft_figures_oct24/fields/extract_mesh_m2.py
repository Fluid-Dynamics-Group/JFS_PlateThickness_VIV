#!/usr/bin/env python3
"""M2 mesh of the mesh study (run_L2_mid_re152, 32 284 cells): front-plane
cell edges in (x/D, y/D) from the cylinder centre, and the domain extent.
Writes fields/mesh_M2.npz (seg [n, 2, 2], bbox)."""
import os
import sys
import numpy as np
sys.path.insert(0, "/home/iman/publication")
import foamreader as fr

CASE = "/media/iman/Expansion/ubuntu_system/run_L2_mid_re152/CFD"
XC, YC, D = 0.2, 0.2, 0.1
HERE = os.path.dirname(os.path.abspath(__file__))

pts = fr.read_points(CASE)
offs, verts = fr.read_faces(CASE)
bnd = fr.read_boundary(CASE)
n, s, _ = bnd["front"]
segs = set()
for f in range(s, s + n):
    v = verts[offs[f]:offs[f + 1]]
    for a, b in zip(v, np.roll(v, -1)):
        segs.add((min(a, b), max(a, b)))
segs = np.array(sorted(segs))
P = (pts[:, :2] - [XC, YC]) / D
seg = P[segs]                                  # [n, 2, 2]
bbox = (P[:, 0].min(), P[:, 0].max(), P[:, 1].min(), P[:, 1].max())
np.savez_compressed(f"{HERE}/mesh_M2.npz", seg=seg.astype(np.float32),
                    bbox=np.array(bbox), ncell=n)
print("front faces (cells)", n, "edges", len(seg), "bbox x/D, y/D", np.round(bbox, 3))
