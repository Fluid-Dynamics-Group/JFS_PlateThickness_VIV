#!/usr/bin/env python3
"""Pull the deformed centreline of the splitter plate out of one CoCoNuT run.

The summary figure reports the tip only; this one needs the whole plate, so it
goes back to `case_results.pickle`, which stores the displacement of every
structural interface node at every time step (interface_x: plateTop_input,
plateEnd_input, plateBottom_input).

Centreline
----------
The interface carries the two faces of the plate, each duplicated on the two
spanwise planes z = +-0.005 of the 2D mesh.  One z plane is kept and the top and
bottom faces are averaged node by node -- they share the same 99 chordwise
stations -- so the plate is reduced to the single line that the reference figure
(Sahu, Furquan & Mittal 2019, figure 11) draws.  Both components are kept: a
beam bending through a large angle pulls its tip upstream, and the reference
figure shows exactly that.

What is written, per case (shapes/<tag>.npz)
--------------------------------------------
    x0, y0          undeformed centreline                    [m]
    t_snap          the instants drawn in the figure          [s]
    xs, ys          deformed centreline at those instants     [m]
    t_pod, v_pod    tail history of the lateral deflection, on the same
                    stations, used for the modal decomposition
    t_tip, uy_tip   tip lateral displacement over the whole record

The choice of instants is made here, not in the plotting script: one full
dominant period at the end of the record for a case that flaps, and, for a case
whose response has decayed, the single shape at the largest tip excursion left
in the tail.
"""
import sys as _sys, pathlib as _pl  # repository root on sys.path, for paths.py
if "paths" not in _sys.modules:
    _sys.path.insert(0, str(next(_q for _q in _pl.Path(__file__).resolve().parents if (_q / "paths.py").is_file())))
from paths import P  # noqa: E402
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "shapes")
TUREK = P("/media/iman/data/coconut/examples/turek")
RR = f"{TUREK}/revised_reynolds"
from drives import EXP, UP30 as UP30_DIR, UP90 as UP90_DIR   # noqa: E402

D = 0.1
T_REL = 4.0          # release
WIN = 5.0            # converged tail
N_SNAP = 16          # instants drawn over one period
N_POD = 400          # instants used for the modal decomposition

# tag -> (directory, U_p*, h/D).  The two families share the U_p* = 25,
# h/D = 0.3 run: it is the last station of the thickness sweep and the third of
# the reduced-velocity sweep, and it is stored once, under UP25.
CASES = {
    # --- category 2: h/D = 0.3, U_p* swept ---------------------------------
    # UP5 and UP15 continued on the external drive long after the copies under
    # TUREK stopped: t = 53.4 s vs 43.9 s, and 43.1 s vs 37.0 s.  The long
    # records are the ones to decompose -- both cases are still decaying, so a
    # longer tail is a tighter bound on the residual.  (2026-09-22)
    "UP5":   (f"{EXP}/openfoam2d_kratos_structure2d_t03d_UP5",   5, 0.3),
    "UP15":  (f"{EXP}/openfoam2d_kratos_structure2d_t03d_UP15",  15, 0.3),
    "UP25":  (f"{TUREK}/openfoam2d_kratos_structure2d_t03d_UP25",  25, 0.3),
    "UP30":  (UP30_DIR,                                             30, 0.3),
    "UP35":  (f"{TUREK}/openfoam2d_kratos_structure2d_t03d_UP35",  35, 0.3),
    "UP50":  (f"{TUREK}/openfoam2d_kratos_structure2d_t03d_UP50",  50, 0.3),
    "UP70":  (f"{TUREK}/openfoam2d_kratos_structure2d_t03d_UP70",  70, 0.3),
    "UP100": (f"{TUREK}/openfoam2d_kratos_structure2d_t03d_UP100", 100, 0.3),
    "UP90":  (UP90_DIR,                                             90, 0.3),
    # --- category 1: U_p* = 25, thickness varied ---------------------------
    "t01d":  (f"{RR}/0.1D_seed_fe35", 25, 0.1),
    "t02d":  (f"{RR}/0.2D_rampU",     25, 0.2),
}

# cases that reach a sustained limit cycle; the rest decay to a fixed shape
SUSTAINED = {"UP30", "UP35", "UP50", "UP70", "UP90", "UP100", "t01d", "t02d"}


def dominant(t, y, pad=8):
    """Spectral peak [Hz], Hanning + zero pad + parabolic refinement."""
    y = y - y.mean()
    n = len(y) * pad
    s = np.abs(np.fft.rfft(y * np.hanning(len(y)), n=n))
    f = np.fft.rfftfreq(n, np.median(np.diff(t)))
    s[0] = 0.0
    i = int(np.argmax(s))
    if 0 < i < len(s) - 1:
        a, b, c = s[i - 1], s[i], s[i + 1]
        den = a - 2 * b + c
        if den:
            i = i + 0.5 * (a - c) / den
    return float(np.interp(i, np.arange(len(f)), f))


def node_index(interface):
    """Row indices into solution_x of the (x, y) dof of every node, per part."""
    probe = interface.copy()
    probe.set_interface_data(np.arange(interface.size, dtype=float))
    return {name: np.rint(probe.get_variable_data(name, var)).astype(int)
            for name, var in interface.model_part_variable_pairs}


def main(tag):
    import pickle
    case_dir, up, hd = CASES[tag]
    with open(os.path.join(case_dir, "case_results.pickle"), "rb") as f:
        res = pickle.load(f)

    sol, ix = res["solution_x"], res["interface_x"]
    dt = res["delta_t"]
    t = res["timestep_start"] * dt + np.arange(sol.shape[1]) * dt
    idx = node_index(ix)

    # --- chordwise stations: one z plane, top and bottom paired by x0 -------
    top, bot = ix.get_model_part("plateTop_input"), ix.get_model_part("plateBottom_input")
    kt = np.where(top.z0 > 0)[0][np.argsort(top.x0[top.z0 > 0])]
    kb = np.where(bot.z0 > 0)[0][np.argsort(bot.x0[bot.z0 > 0])]
    assert np.allclose(top.x0[kt], bot.x0[kb])
    x0 = top.x0[kt]
    y0 = 0.5 * (top.y0[kt] + bot.y0[kb])          # the plate mid-line

    rt, rb = idx["plateTop_input"][kt], idx["plateBottom_input"][kb]
    end = idx["plateEnd_input"]

    def centreline(j):
        """Deformed mid-line at time index j: (x, y) [m]."""
        u = 0.5 * (sol[rt[:, :2], j] + sol[rb[:, :2], j])
        return x0 + u[:, 0], y0 + u[:, 1]

    # --- tip history over the whole record ---------------------------------
    uy_tip = sol[end[:, 1], :].mean(axis=0)

    # --- the tail: modal decomposition and the drawn instants --------------
    m = t >= max(T_REL, t[-1] - WIN)
    jt = np.where(m)[0]
    f = dominant(t[jt], uy_tip[jt])
    period = 1.0 / f if f > 0 else np.nan

    jp = jt[np.linspace(0, len(jt) - 1, min(N_POD, len(jt))).astype(int)]
    v_pod = np.array([centreline(j)[1] for j in jp]) - y0     # lateral deflection

    if tag in SUSTAINED and np.isfinite(period):
        # one full cycle, ending on the last step of the record
        n = max(2, int(round(period / dt)))
        j_snap = np.linspace(len(t) - 1 - n, len(t) - 1, N_SNAP).astype(int)
    else:
        # a decayed case has one shape to show: take it at the largest tip
        # excursion left in the tail, not at whatever phase the record stopped
        j_snap = np.array([jt[np.argmax(np.abs(uy_tip[jt]))]])

    xs, ys = zip(*(centreline(j) for j in j_snap))

    os.makedirs(OUT, exist_ok=True)
    np.savez(os.path.join(OUT, f"{tag}.npz"),
             x0=x0, y0=y0, up=up, hd=hd, f_tip=f, period=period, dt=dt,
             t_snap=t[j_snap], xs=np.array(xs), ys=np.array(ys),
             t_pod=t[jp], v_pod=v_pod,
             t_tip=t[::10], uy_tip=uy_tip[::10],
             sustained=tag in SUSTAINED)
    print(f"{tag:6s} U_p*={up:4d} h/D={hd:.1f}  t=[{t[0]:.1f},{t[-1]:.1f}]  f_tip={f:.4f} Hz  "
          f"snapshots={len(j_snap)}  max|uy_tip|/D={np.abs(uy_tip[jt]).max()/D:.4g}")


if __name__ == "__main__":
    for tag in (sys.argv[1:] or list(CASES)):
        main(tag)
