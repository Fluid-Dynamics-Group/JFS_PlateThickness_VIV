#!/usr/bin/env python3
"""Which Euler-Bernoulli mode is each flexible case actually vibrating in?

The plate is clamped where it meets the cylinder and free at the tip, so the
natural comparison for its deformed centreline is the cantilever eigenfunctions

    phi_n(s) = cosh(b_n s) - cos(b_n s) - sig_n [ sinh(b_n s) - sin(b_n s) ],
    sig_n    = (cosh b_n + cos b_n) / (sinh b_n + sin b_n),

with b_n L = 1.875104, 4.694091, 7.854757, 10.995541 and s the arclength
fraction along the plate.  The measured field is decomposed the same way Sahu,
Furquan & Mittal (2019, figure 12) do it -- proper orthogonal decomposition of
the fluctuating deflection over the converged tail -- and each POD mode is then
projected onto the cantilever modes, so "mode 2" means the POD mode that carries
the motion is the second cantilever eigenfunction, not merely that something is
oscillating.

The static part of the deflection (the mean shape) is reported separately: a
case that has decayed has no fluctuation left to decompose, and what is drawn in
the figure is that mean shape.
"""
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SH = os.path.join(HERE, "shapes")

BETA = np.array([1.875104, 4.694091, 7.854757, 10.995541])
TAGS = ["UP5", "UP15", "UP25", "UP30", "UP35", "UP50", "UP70", "UP90",
        "t01d", "t02d"]


def eb_modes(s):
    """Cantilever eigenfunctions phi_n(s), n = 1..4, on the stations s in [0,1]."""
    out = []
    for b in BETA:
        sig = (np.cosh(b) + np.cos(b)) / (np.sinh(b) + np.sin(b))
        out.append(np.cosh(b * s) - np.cos(b * s)
                   - sig * (np.sinh(b * s) - np.sin(b * s)))
    return np.array(out)


def content(psi, phi, w):
    """Fraction of the energy of psi carried by each cantilever mode."""
    a = (phi * psi * w).sum(axis=1) / (phi * phi * w).sum(axis=1)
    e = a ** 2 * (phi * phi * w).sum(axis=1)
    return e / (psi * psi * w).sum(), a


def analyse(tag):
    d = np.load(os.path.join(SH, f"{tag}.npz"))
    x0, v = d["x0"], d["v_pod"]
    s = (x0 - x0[0]) / (x0[-1] - x0[0])
    w = np.gradient(s)                      # trapezoid weights on the stations
    phi = eb_modes(s)

    mean = v.mean(axis=0)
    fluct = v - mean
    u, sv, vt = np.linalg.svd(fluct, full_matrices=False)
    energy = sv ** 2 / (sv ** 2).sum()

    r = {"tag": tag, "up": int(d["up"]), "f": float(d["f_tip"]),
         "sustained": bool(d["sustained"]),
         "rms_fluct": float(np.sqrt((fluct ** 2).mean())),
         "mean_tip": float(mean[-1]), "energy": energy[:3]}
    r["mean_content"] = content(mean, phi, w)[0] if np.any(mean) else np.zeros(4)
    r["pod1_content"] = content(vt[0], phi, w)[0]
    r["pod2_content"] = content(vt[1], phi, w)[0]

    # the whole fluctuating field at once, not mode by mode: how much of the
    # energy of v'(s, t), summed over the tail, each cantilever mode carries
    nrm = (phi * phi * w).sum(axis=1)
    a = (fluct[:, None, :] * phi[None] * w).sum(axis=2) / nrm
    e = (a ** 2 * nrm).sum(axis=0)
    r["split"] = e / (fluct ** 2 * w).sum()
    r["static_split"] = (content(mean, phi, w)[0] if np.any(mean)
                         else np.zeros(4))
    return r


def label(r, thresh=0.70):
    """Short in-panel description of the modal content."""
    sp = r["split"] if r["sustained"] else r["static_split"]
    order = np.argsort(sp)[::-1]
    if sp[order[0]] >= thresh:
        return f"mode {order[0] + 1}"
    return f"modes {min(order[:2]) + 1} + {max(order[:2]) + 1}"


if __name__ == "__main__":
    fmt = lambda a: " ".join(f"{100 * x:5.1f}" for x in a[:4])
    print(f"{'case':6s} {'U_p*':>5} {'f[Hz]':>7} | {'static shape: EB 1-4':>25} | "
          f"{'fluctuation: EB 1-4':>25} | {'POD1':>6} {'POD2':>6} | label")
    for tag in TAGS:
        if not os.path.exists(os.path.join(SH, f"{tag}.npz")):
            continue
        r = analyse(tag)
        print(f"{r['tag']:6s} {r['up']:5d} {r['f']:7.4f} | {fmt(r['static_split']):>25} | "
              f"{fmt(r['split']):>25} | {100 * r['energy'][0]:5.1f}% "
              f"{100 * r['energy'][1]:5.1f}% | {label(r)}")
