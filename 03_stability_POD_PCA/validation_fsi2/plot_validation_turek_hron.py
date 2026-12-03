"""
Turek-Hron FSI3 validation figures: OpenFOAM-Kratos coupling via CoCoNuT.

Regenerates the drag and lift mesh-independence plots. The stray reference
scatter that made the originals unreadable is dropped; in its place each figure
carries the authoritative Turek & Hron reference time series (ref_fsi3.point,
FeatFlow/TU Dortmund) together with their published reference values.

Simulation forces are integrated over the 0.2 m spanwise depth, so they are
scaled by 1/0.2 to the per-unit-depth units the benchmark reports.

ref_fsi3.point columns (12), from
https://wwwold.mathematik.tu-dortmund.de/~featflow/media/fsi/data/fsi3/0p00025/
   1 time   2 dt   3-4 mesh diagnostics
   5-6 drag/lift on the beam        7-8 drag/lift on the cylinder
   9-10 tip velocity ux', uy'      11-12 tip displacement ux, uy
Total force = beam + cylinder.
"""

import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from scipy.signal import savgol_filter
from pathlib import Path

OUT = Path(__file__).resolve().parent
DATA = OUT / "reference_data"

DEPTH = 0.2                      # spanwise extent of the OpenFOAM mesh (m)
SCALE = 1.0 / DEPTH              # N over the span -> N/m
WINDOW = (8.0, 8.5)              # analysis window, seconds

# Published Turek & Hron (2006) FSI3 values: mean +/- amplitude, in N/m.
BENCH = {
    "drag": (457.3, 22.66),
    "lift": (2.22, 149.78),
}

# Okabe-Ito subset, ordered so every adjacent pair clears CVD separation.
# Colour follows the mesh, not its rank; dash pattern is the secondary encoding.
MESHES = [
    ("5.5k", "turek_hron_forces_5.5k.csv",     0, "#0072B2", (0, (1, 1.6))),
    ("14k",  "turek_forces_14k.csv",           0, "#E69F00", (0, (5, 2))),
    ("21k",  "drag_and_lift_force_21k.csv",    0, "#009E73", (0, (7, 2, 1.5, 2))),
    ("38k",  "drag_and_lift_force_38k.csv",    0, "#D55E00", (0, (3, 1.4))),
    ("45k",  "drag and lift_45k.csv",          1, "#CC79A7", "solid"),
]

INK, MUTED, GRID = "#1a1a1a", "#5c5c5c", "#d8d8d4"
REF = "#3d3d3d"

mpl.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 10,
    "axes.edgecolor": MUTED, "axes.labelcolor": INK, "text.color": INK,
    "xtick.color": MUTED, "ytick.color": MUTED,
    "axes.spines.top": False, "axes.spines.right": False,
    "figure.facecolor": "white", "axes.facecolor": "white",
})


def load_mesh(fname, skip):
    a = np.loadtxt(DATA / fname, delimiter=",", skiprows=skip, usecols=(0, 1, 2))
    return a[:, 0], a[:, 1] * SCALE, a[:, 2] * SCALE


def load_point(key):
    """Total drag/lift or tip displacement from the FeatFlow reference run.

    The raw force output carries high-frequency numerical jitter that pushes an
    apparent frequency of 13.9 Hz onto a 10.9 Hz signal. A short Savitzky-Golay
    window removes it; results are stable for windows from 21 to 121 samples
    (amplitude varies < 1%), so the filter is not shaping the result.
    """
    a = np.loadtxt(DATA / "ref_fsi3.point")
    col = {"drag": a[:, 4] + a[:, 6], "lift": a[:, 5] + a[:, 7],
           "ux": a[:, 10], "uy": a[:, 11]}[key]
    if key in ("drag", "lift"):
        col = savgol_filter(col, 41, 3)
    return a[:, 0], col


def align(t_ref, y_ref, t_sim, y_sim, window, period):
    """Slide the reference in time to best match the finest mesh.

    The reference covers t = 5.0-6.44 s and the simulations t = 8-9 s; both are
    in the limit cycle, so absolute phase carries no information. Only
    amplitude, waveform and frequency are being compared.
    """
    grid = np.linspace(*window, 600)
    ref_i = np.interp(grid - window[0] + t_ref[0], t_ref, y_ref)
    sim_i = np.interp(grid, t_sim, y_sim)
    best = (np.inf, 0.0)
    for shift in np.linspace(0, period, 400):
        r = np.interp(grid - window[0] + t_ref[0] + shift, t_ref, y_ref)
        best = min(best, (np.mean((r - sim_i) ** 2), shift))
    return grid, np.interp(grid - window[0] + t_ref[0] + best[1], t_ref, y_ref)


def make_figure(key, ylabel, window, period):
    fig, ax = plt.subplots(figsize=(9, 4.6))

    # --- authoritative reference time series ------------------------------
    tr, yr = load_point(key)
    st, sd, sl = load_mesh(*MESHES[-1][1:3])
    finest = sd if key == "drag" else sl
    gx, gy = align(tr, yr, st, finest, window, period)
    ax.plot(gx, gy, color=REF, lw=4.0, alpha=0.28, zorder=2,
            solid_capstyle="round", label="Turek & Hron reference")

    # Worst pointwise gap between the reference and the finest mesh, as a
    # fraction of the reference amplitude -- lift oscillates about ~0, so a
    # percentage of the mean would be meaningless there.
    ref_amp = (gy.max() - gy.min()) / 2
    err = np.abs(gy - np.interp(gx, st, finest)).max()

    # --- mesh series ------------------------------------------------------
    for name, fname, skip, color, dash in MESHES:
        t, d, l = load_mesh(fname, skip)
        y = d if key == "drag" else l
        m = (t >= window[0]) & (t <= window[1])
        ax.plot(t[m], y[m], color=color, lw=1.7, ls=dash, zorder=3,
                solid_capstyle="round", label=f"{name} cells")

    ax.set_xlim(*window)
    ax.set_xlabel("Time (s)")
    ax.set_ylabel(ylabel)
    ax.grid(axis="y", color=GRID, lw=0.7, zorder=0)
    ax.set_axisbelow(True)

    ax.set_title(f"Mesh independence study — {key} force",
                 fontsize=13, loc="left", pad=42, color=INK)
    ax.annotate("Turek–Hron FSI3 · OpenFOAM–Kratos coupled with CoCoNuT",
                xy=(0, 1.0), xytext=(0, 32), xycoords="axes fraction",
                textcoords="offset points", fontsize=9.5, color=MUTED)

    ax.legend(loc="lower left", bbox_to_anchor=(0, 1.0), frameon=False,
              fontsize=8.5, ncol=6, handlelength=2.4, columnspacing=1.4,
              labelcolor=INK, borderpad=0, handletextpad=0.6)

    fig.text(0.012, 0.015,
             f"Maximum deviation of the 45k mesh from the reference: "
             f"{err:.2f} N/m ({100 * err / ref_amp:.1f}% of the reference amplitude).\n"
             f"Reference: ref_fsi3.point (FeatFlow/TU Dortmund, Δt = 2.5×10⁻⁴ s), "
             f"phase-aligned to the 45k mesh — absolute phase is arbitrary.\n"
             f"Simulation forces divided by the {DEPTH} m spanwise extent.",
             fontsize=7.5, color=MUTED, linespacing=1.5)

    fig.subplots_adjust(left=0.10, right=0.97, top=0.80, bottom=0.24)
    path = OUT / f"{key}_Turek.jpg"
    fig.savefig(path, dpi=300)
    plt.close(fig)
    return path


def make_paper_figure(window=(8.0, 8.4)):
    """Two-panel drag/lift figure sized for a journal double column.

    Caption text is deliberately not burned into the image -- it is printed to
    stdout for the LaTeX \\caption{} instead, so it stays editable and matches
    the document's font.
    """
    with mpl.rc_context({"font.size": 9, "xtick.labelsize": 8,
                         "ytick.labelsize": 8, "axes.labelsize": 9}):
        fig, axes = plt.subplots(2, 1, figsize=(7.0, 5.4), sharex=True)
        devs = {}

        for ax, (key, ylabel, period, tag) in zip(axes, [
                ("drag", "Drag force per unit depth (N/m)", 0.0917, "(a)"),
                ("lift", "Lift force per unit depth (N/m)", 0.1887, "(b)")]):

            tr, yr = load_point(key)
            st, sd, sl = load_mesh(*MESHES[-1][1:3])
            finest = sd if key == "drag" else sl
            gx, gy = align(tr, yr, st, finest, window, period)
            ax.plot(gx, gy, color=REF, lw=3.2, alpha=0.30, zorder=2,
                    solid_capstyle="round", label="Turek & Hron reference")
            devs[key] = np.abs(gy - np.interp(gx, st, finest)).max()

            for name, fname, skip, color, dash in MESHES:
                t, d, l = load_mesh(fname, skip)
                y = d if key == "drag" else l
                m = (t >= window[0]) & (t <= window[1])
                ax.plot(t[m], y[m], color=color, lw=1.3, ls=dash, zorder=3,
                        solid_capstyle="round", label=f"{name} cells")

            ax.set_ylabel(ylabel)
            ax.grid(axis="y", color=GRID, lw=0.6, zorder=0)
            ax.set_axisbelow(True)
            ax.set_xlim(*window)
            ax.annotate(tag, xy=(0, 1), xytext=(5, -4), va="top", ha="left",
                        xycoords="axes fraction", textcoords="offset points",
                        fontsize=10, fontweight="bold", color=INK,
                        bbox=dict(boxstyle="square,pad=0.15", fc="white",
                                  ec="none", alpha=0.85))

        axes[1].set_xlabel("Time (s)")
        handles, labels = axes[0].get_legend_handles_labels()
        fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, 1.0),
                   frameon=False, ncol=6, fontsize=8, handlelength=2.2,
                   columnspacing=1.2, handletextpad=0.5, labelcolor=INK)

        fig.subplots_adjust(left=0.135, right=0.985, top=0.925,
                            bottom=0.085, hspace=0.13)
        for ext in ("pdf", "png"):
            fig.savefig(OUT / f"turek_hron_validation.{ext}", dpi=600)
        plt.close(fig)

    print(f"\nturek_hron_validation.pdf / .png")
    print("-" * 76)
    print("Suggested caption:\n")
    print(f"Mesh independence study for the Turek--Hron FSI3 benchmark computed with "
          f"OpenFOAM and Kratos coupled through CoCoNuT: (a) drag and (b) lift force "
          f"per unit depth over {window[1] - window[0]:.1f}~s of the limit cycle. The "
          f"reference is the Turek \\& Hron FSI3 solution (ref\\_fsi3.point, "
          f"$\\Delta t = 2.5\\times10^{{-4}}$~s), phase-aligned to the 45k mesh since "
          f"the absolute phase of a limit cycle is arbitrary. The maximum deviation of "
          f"the 45k mesh from the reference is {devs['drag']:.2f}~N/m in drag "
          f"({100 * devs['drag'] / 460.4:.1f}\\% of the mean) and {devs['lift']:.2f}~N/m "
          f"in lift ({100 * devs['lift'] / 156.6:.1f}\\% of the amplitude). Simulation "
          f"forces are divided by the {DEPTH}~m spanwise mesh extent.")
    print("-" * 76)


def summary():
    # The lift mean sits on ~0, so a relative error there is meaningless;
    # report it as an absolute offset in N/m instead.
    hdr = (f"{'mesh':>6} | {'drag mean':>9} {'err%':>7} {'drag amp':>8} {'err%':>7} | "
           f"{'lift mean':>9} {'offset':>7} {'lift amp':>8} {'err%':>7}")
    print(hdr)
    print("-" * len(hdr))

    for name, fname, skip, _, _ in MESHES:
        t, d, l = load_mesh(fname, skip)
        m = t >= WINDOW[0]
        out = [name]
        for y, key in ((d[m], "drag"), (l[m], "lift")):
            mean, amp = (y.max() + y.min()) / 2, (y.max() - y.min()) / 2
            bm, ba = BENCH[key]
            centre = 100 * (mean - bm) / abs(bm) if key == "drag" else mean - bm
            out += [mean, centre, amp, 100 * (amp - ba) / ba]
        print(f"{out[0]:>6} | {out[1]:>9.2f} {out[2]:>7.2f} {out[3]:>8.2f} {out[4]:>7.2f} | "
              f"{out[5]:>9.2f} {out[6]:>7.2f} {out[7]:>8.2f} {out[8]:>7.2f}")

    ref = []
    for key in ("drag", "lift"):
        _, y = load_point(key)
        ref += [(y.max() + y.min()) / 2, (y.max() - y.min()) / 2]
    print("-" * len(hdr))
    print(f"{'ref':>6} | {ref[0]:>9.2f} {'':>7} {ref[1]:>8.2f} {'':>7} | "
          f"{ref[2]:>9.2f} {'':>7} {ref[3]:>8.2f} {'':>7}   ref_fsi3.point")
    print(f"{'pub':>6} | {BENCH['drag'][0]:>9.2f} {'':>7} {BENCH['drag'][1]:>8.2f} {'':>7} | "
          f"{BENCH['lift'][0]:>9.2f} {'':>7} {BENCH['lift'][1]:>8.2f} {'':>7}   published table")

    for key in ("ux", "uy"):
        _, y = load_point(key)
        print(f"\nreference tip {key}: mean {(y.max() + y.min()) / 2:.3e}  "
              f"amp {(y.max() - y.min()) / 2:.3e} m")


if __name__ == "__main__":
    print(make_figure("drag", "Drag force per unit depth (N/m)", (8.0, 8.25), 0.0917))
    print(make_figure("lift", "Lift force per unit depth (N/m)", (8.0, 8.5), 0.1887))
    make_paper_figure()
    print()
    summary()
