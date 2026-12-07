#!/usr/bin/env python3
"""
Tip-displacement plots for the 0.1D_seed_fe35 (revised-Reynolds) Turek FSI case.

Produces:
  1. tip_displacement_0.1D_seed_fe35.png        -- this case alone (ux, uy vs t)
  2. tip_displacement_comparison_5cases.png     -- the June-21 four-case
        comparison with this case overlaid as a fifth curve.

Tracks Turek point A (trailing-edge midpoint of the flag, ~(0.6, 0.2)) on the
plateEnd interface, exactly as in compare_tip_displacement_4cases.py.
"""
import sys as _sys, pathlib as _pl  # repository root on sys.path, for paths.py
if "paths" not in _sys.modules:
    _sys.path.insert(0, str(next(_q for _q in _pl.Path(__file__).resolve().parents if (_q / "paths.py").is_file())))
from paths import P  # noqa: E402
import os
import pickle
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = P("/media/iman/data/coconut/examples/turek")
THIS_CASE = os.path.join(BASE, "revised_reynolds/0.1D_seed_fe35")
THIS_LABEL = "0.1D_seed_fe35"

# four reference cases, stitched in time order (same definition as the
# June-21 compare_tip_displacement_4cases.py report figure).
REF_CASES = {
    "E2400k_dt25us": ([("openfoam2d_kratos_structure2d_E2400k",        "case_results.pickle"),
                       ("openfoam2d_kratos_structure2d_E2400k_dt25us", "case_results.pickle")], "tab:blue"),
    "t03d_E2400k":   ([("openfoam2d_kratos_structure2d_t03d_E2400k",   "case_results.pickle")], "tab:green"),
    "t01d_UP25":     ([("openfoam2d_kratos_structure2d_t01d_UP25",     "case_results.pickle")], "tab:red"),
    "t03d_UP25":     ([("openfoam2d_kratos_structure2d_t03d_UP25",     "case_results.pickle")], "tab:purple"),
}


def extract_tip(pickle_path):
    """Return (t, ux, uy, tip_xy) for Turek point A from a results pickle."""
    res = pickle.load(open(pickle_path, "rb"))
    sol   = res["solution_x"]              # (n_dof, n_steps) displacement interface
    dt    = res["delta_t"]
    ts0   = res["timestep_start"]
    ix    = res["interface_x"]
    nstep = sol.shape[1]
    t     = (ts0 + np.arange(nstep)) * dt  # physical time of every saved column

    offset = 0
    tip_rows = None
    tip_xy = None
    for mp_name, var in ix.model_part_variable_pairs:
        mp = ix.get_model_part(mp_name)
        n  = mp.size
        if mp_name.startswith("plateEnd"):
            j = int(np.argmin(np.abs(mp.y0 - 0.2)))      # tip / point A
            base = offset + 3 * j
            tip_rows = (base + 0, base + 1)              # ux, uy rows
            tip_xy = (mp.x0[j], mp.y0[j])
        offset += n * 3

    if tip_rows is None:
        raise RuntimeError(f"no plateEnd model part found in {pickle_path}")
    return t, sol[tip_rows[0]], sol[tip_rows[1]], tip_xy


def extract_stitched(segments):
    """Extract and time-splice a list of (case_name, pickle_name) segments."""
    segs = []
    for case_name, pickle_name in segments:
        path = os.path.join(BASE, case_name, pickle_name)
        try:
            t, ux, uy, tip_xy = extract_tip(path)
        except Exception as e:
            print(f"!!  {case_name}: SKIPPED ({e})")
            continue
        segs.append((t, ux, uy, tip_xy, case_name))
    if not segs:
        return None
    segs.sort(key=lambda s: s[0][0])
    t_all, ux_all, uy_all = [], [], []
    for i, (t, ux, uy, _tip, _cn) in enumerate(segs):
        cutoff = segs[i + 1][0][0] if i + 1 < len(segs) else np.inf
        m = t < cutoff
        t_all.append(t[m]); ux_all.append(ux[m]); uy_all.append(uy[m])
    return (np.concatenate(t_all), np.concatenate(ux_all),
            np.concatenate(uy_all), segs[-1][3])


# ── this case ───────────────────────────────────────────────────────────────
t, ux, uy, tip_xy = extract_tip(os.path.join(THIS_CASE, "case_results.pickle"))
print(f"--- {THIS_LABEL} ---")
print(f"  physical time:  {t[0]:.4f} s -> {t[-1]:.4f} s   ({len(t)} saved steps)")
print(f"  tip point A at  (x={tip_xy[0]:.4f}, y={tip_xy[1]:.4f})")
print(f"  final tip displacement:  ux={ux[-1]:+.5e} m   uy={uy[-1]:+.5e} m")
print(f"  uy range (last 2 s):  [{uy[t>t[-1]-2].min():+.4e}, {uy[t>t[-1]-2].max():+.4e}] m")

# figure 1 — this case alone
fig, ax = plt.subplots(2, 1, figsize=(11, 6.5), sharex=True)
ax[0].plot(t, uy, color="tab:red", lw=0.9)
ax[0].set_ylabel("tip $u_y$  [m]")
ax[0].set_title(f"{THIS_LABEL}: Turek flag-tip (point A) displacement  —  "
                f"t = {t[0]:.2f} … {t[-1]:.2f} s")
ax[0].grid(True, ls=":", alpha=0.6)
ax[1].plot(t, ux, color="tab:blue", lw=0.9)
ax[1].set_ylabel("tip $u_x$  [m]")
ax[1].set_xlabel("time  [s]")
ax[1].grid(True, ls=":", alpha=0.6)
plt.tight_layout()
out1 = os.path.join(THIS_CASE, f"tip_displacement_{THIS_LABEL}.png")
plt.savefig(out1, dpi=200)
plt.close(fig)
print(f"  saved {out1}")

# ── reference cases ───────────────────────────────────────────────────────────
ref = {}
for label, (segments, colour) in REF_CASES.items():
    r = extract_stitched(segments)
    if r is None:
        continue
    rt, rux, ruy, rtip = r
    ref[label] = dict(t=rt, ux=rux, uy=ruy, colour=colour)
    print(f"--- {label} ---  t: {rt[0]:.2f} -> {rt[-1]:.2f} s  ({len(rt)} steps)")

# figure 2 — comparison (this case overlaid on the four references)
fig, ax = plt.subplots(2, 1, figsize=(12, 7.5), sharex=True)
for label, d in ref.items():
    ax[0].plot(d["t"], d["uy"], color=d["colour"], lw=0.9, label=label)
    ax[1].plot(d["t"], d["ux"], color=d["colour"], lw=0.9, label=label)
# this case, drawn thicker/black so it stands out
ax[0].plot(t, uy, color="k", lw=1.3, label=THIS_LABEL)
ax[1].plot(t, ux, color="k", lw=1.3, label=THIS_LABEL)
ax[0].set_ylabel("tip $u_y$  [m]")
ax[0].set_title("Turek flag-tip (point A) displacement — case comparison "
                f"(+ {THIS_LABEL})")
ax[0].grid(True, ls=":", alpha=0.6)
ax[0].legend(loc="best", ncol=3)
ax[1].set_ylabel("tip $u_x$  [m]")
ax[1].set_xlabel("time  [s]")
ax[1].grid(True, ls=":", alpha=0.6)
ax[1].legend(loc="best", ncol=3)
plt.tight_layout()
out2 = os.path.join(THIS_CASE, "tip_displacement_comparison_5cases.png")
plt.savefig(out2, dpi=200)
plt.close(fig)
print(f"\nsaved {out2}")
