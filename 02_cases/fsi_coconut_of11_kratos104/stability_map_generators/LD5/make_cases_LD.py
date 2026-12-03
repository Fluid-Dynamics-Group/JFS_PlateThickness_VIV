#!/usr/bin/env python3
"""Plate-length test cases for the stability-map boundary: L/D = 2 and 5.

For every row of the L/D = 3.5 map (pronghorn_boundary, fig_stability_map_onoff,
2026-10-30) the UNSTABLE run that sits next to the stable region is repeated
with a shorter (L/D = 2) and a longer (L/D = 5) plate, same h/D and U_p*.

Each case is built by pronghorn_boundary/make_cases.make_case (L/D = 3.5,
unchanged), then changed for the plate length L (root on the cylinder at
x/D = 0.5, tip at x = 0.25 + L):
  * fluid blockMesh: the plate-tip column x = 0.6 -> x_tip; the plate block
    keeps its streamwise cell size (H3 = 78 * plate length / 0.3005 m);
  * Kratos flag: every node's fractional position between root and tip kept,
    tip moved to x_tip (same 174 x 14 quads);
  * Young's modulus for the same U_p* (f_n = U/(U_p* D), first clamped-free
    mode): E = 6.390952e8 (0.03/h)^2 / U_p*^2 * (L / 0.35)^4  [Pa];
  * tip monitor at (x_tip, 0.2).
The initial kick (apply_initial_kick_process.py) takes its root and length
from the flag nodes, so it needs no change.  Everything else -- dt, kick,
coupling, 20 s of flow, the job script -- is the L/D = 3.5 setup.

Run on the workstation with OpenFOAM 11 sourced:
    source /opt/openfoam11/etc/bashrc && python3 make_cases_LD.py
    ... python3 make_cases_LD.py --batch3     (RUNS3 only, appended to cases.csv)
    ... python3 make_cases_LD.py --batch4     (RUNS4 only, appended to cases.csv)
    ... python3 make_cases_LD.py --batch5     (RUNS5 only, appended to cases.csv)
    ... python3 make_cases_LD.py --batch6     (RUNS6 contingency, appended to cases.csv)
    ... python3 make_cases_LD.py --batch7     (RUNS7: 0.2/35, 0.5/45, appended to cases.csv)
    ... python3 make_cases_LD.py --batch8     (RUNS8: 0.6/35, appended to cases.csv)
"""
import csv, json, os, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
PB = "/media/iman/Expansion/ubuntu_system/pronghorn_boundary"
sys.path.insert(0, PB)
import make_cases as mc                                   # noqa: E402

T = "/media/iman/data/coconut/examples/turek"
mc.TUREK, mc.SETUP = T, os.path.join(T, "setup_files")
mc.TEMPLATE = os.path.join(T, "openfoam2d_kratos_structure2d_t03d_UP35")
mc.HERE = PB                                              # templates/
# built on the local disk (blockMesh on the external drive takes ~10 min a
# case), then copied:  rsync -a ~/pronghorn_boundary_LD_build/cases/ cases/
mc.CASES = os.environ.get("LD_BUILD",
                          os.path.expanduser("~/pronghorn_boundary_LD_build/cases"))

L_REF, X_ROOT_C, X_TIP_REF = 0.35, 0.25, 0.6
H3_REF, PLATE_X0 = 78, 0.299528          # plate block: x = 0.299528 .. tip
LD = (2.0, 5.0)

# unstable runs of the L/D = 3.5 map next to the stable region
# (h/D, U_p*, C_L,rms at L/D = 3.5, where it sits)
RUNS = [
    (0.20, 10, 0.0145, "lower edge, beside the stable band (rigid 0.2 unstable)"),
    (0.20, 25, 0.041, "lower edge, beside stable 0.25/25 and 0.3/25"),
    (0.25, 27.5, 0.0478, "first unstable right of the boundary (0.25/25 stable)"),
    (0.30, 30, 3.03, "first unstable right of the boundary (0.3/27.5 stable)"),
    (0.35, 30, 0.00704, "first unstable right of the boundary (0.35/25 stable)"),
    (0.40, 35, 1.07, "first unstable right of the boundary (0.4/30 stable)"),
    (0.45, 30, 0.0198, "first unstable right of the boundary (0.45/25 stable)"),
    (0.50, 30, 0.024, "first unstable right of the boundary (0.5/25 stable)"),
    (0.55, 20, 0.17, "first unstable right of the boundary (0.55/15 stable)"),
    (0.60, 20, 0.0409, "first unstable right of the boundary (0.6/15 stable)"),
    (0.70, 15, 0.0353, "first unstable right of the boundary (0.7/10 stable)"),
    (0.775, 10, 1.18, "upper edge, beside stable 0.7/10"),
]

# batch 3 (2026-11-01), L/D = 5 only: bracket the L/D = 5 boundary from the
# first provisional results (0.2/10 S, 0.25/27.5 U, 0.3/30 S; rigid L/D = 5
# steady at h/D = 0.1 .. 0.775).  (h/D, U_p*, C_L,rms at L/D = 3.5 or None, why)
RUNS3 = [
    (0.30, 35, 3.73, "row 0.3: 0.3/30 stable at L/D = 5, find the unstable side"),
    (0.30, 40, None, "row 0.3: 0.3/30 stable at L/D = 5, find the unstable side"),
    (0.25, 25, 2.12e-3, "row 0.25: 0.25/27.5 unstable at L/D = 5, find the stable side"),
    (0.25, 20, 2.47e-3, "row 0.25: 0.25/27.5 unstable at L/D = 5, find the stable side"),
    (0.10, 10, None, "bottom edge: rigid 0.1 steady and 0.2/10 stable at L/D = 5"),
    (0.10, 25, 1.290, "bottom edge: rigid 0.1 steady and 0.2/10 stable at L/D = 5"),
    (0.775, 5, None, "top edge: rigid 0.775 steady at L/D = 5, stiffer than 0.775/10"),
]

# batch 4 (2026-11-01, evening), L/D = 5 only: other side of the rows that the
# second transfer called (provisional): 0.4/35 S, 0.55/20 U, 0.6/20 U.
RUNS4 = [
    (0.40, 40, None, "row 0.4: 0.4/35 stable at L/D = 5, find the unstable side"),
    (0.55, 15, 1.36e-3, "row 0.55: 0.55/20 unstable at L/D = 5, find the stable side"),
    (0.60, 15, 8.32e-4, "row 0.6: 0.6/20 unstable at L/D = 5, find the stable side"),
]

# batch 5 (2026-11-08), L/D = 5 only: every L/D = 5 run has settled; these rows
# have only a stable L/D = 5 run, so put a run on the unstable side of each.
RUNS5 = [
    (0.20, 27.5, None, "row 0.2: 0.2/25 stable at L/D = 5, find the unstable side"),
    (0.35, 35, 3.50, "row 0.35: 0.35/30 stable at L/D = 5, find the unstable side"),
    (0.45, 35, None, "row 0.45: 0.45/30 stable at L/D = 5, find the unstable side"),
    (0.50, 35, 0.378, "row 0.5: 0.5/30 stable at L/D = 5, find the unstable side"),
    (0.55, 25, 0.695, "row 0.55: 0.55/20 stable at L/D = 5, find the unstable side"),
    (0.60, 25, 0.133, "row 0.6: 0.6/20 stable at L/D = 5, find the unstable side"),
    (0.70, 20, None, "row 0.7: 0.7/15 stable at L/D = 5, find the unstable side"),
]
# batch 6 (2026-11-10), L/D = 5 only, CONTINGENCY: batch 5 is only ~3.5 s past the
# release.  Each case is the next step up in U_p* for one batch-5 row; submit one ONLY
# if its batch-5 sibling settles STABLE (then that row is still open).
RUNS6 = [
    (0.20, 30, 1.71, "contingency: only if 0.2/27.5 at L/D = 5 settles stable"),
    (0.35, 40, None, "contingency: only if 0.35/35 at L/D = 5 settles stable"),
    (0.45, 40, None, "contingency: only if 0.45/35 at L/D = 5 settles stable"),
    (0.50, 40, None, "contingency: only if 0.5/35 at L/D = 5 settles stable"),
    (0.55, 30, None, "contingency: only if 0.55/25 at L/D = 5 settles stable"),
    (0.60, 30, 0.0394, "contingency: only if 0.6/25 at L/D = 5 settles stable"),
    (0.70, 25, 0.0938, "contingency: only if 0.7/20 at L/D = 5 settles stable"),
]
# batch 7 (2026-11-19), L/D = 5 only: rows 0.20 and 0.50 still have no unstable
# point (0.2/27.5, 0.2/30 and 0.5/35 S; 0.5/40 leaning S at t = 12.4 s, 3.2e-3)
RUNS7 = [
    (0.20, 35, None, "row 0.2: 0.2/27.5 and 0.2/30 stable at L/D = 5, find the unstable side"),
    (0.50, 45, None, "row 0.5: 0.5/35 and 0.5/40 stable at L/D = 5, find the unstable side"),
]
# batch 8 (2026-11-24), L/D = 5 only: 0.6/30 settled STABLE by the last-1 s C_L,rms
# (3.2e-3; check.sh "UNSTABLE" = overall 5.6e-3 incl. kick) -> row 0.60 has no unstable point
RUNS8 = [
    (0.60, 35, None, "row 0.6: 0.6/25 and 0.6/30 stable at L/D = 5, find the unstable side"),
]
BATCH = {3: RUNS3, 4: RUNS4, 5: RUNS5, 6: RUNS6, 7: RUNS7, 8: RUNS8}


def ld_tag(ld):
    return f"LD{ld:g}".replace(".", "p")


def patch_length(c, hd, up, ld):
    L = ld * 0.1
    x_tip = X_ROOT_C + L
    # fluid mesh ----------------------------------------------------------
    cfd = os.path.join(c, "CFD")
    bm = os.path.join(cfd, "system/blockMeshDict")
    s = open(bm).read()
    s, n = re.subn(r"\(0\.6 ", f"({x_tip:.6f} ", s)
    assert n == 12, f"plate-tip vertices: {n}"
    h3 = int(round(H3_REF * (x_tip - PLATE_X0) / (X_TIP_REF - PLATE_X0)))
    s, n = re.subn(r"^H3 \d+;", f"H3 {h3};", s, flags=re.M)
    assert n == 1
    s = s.replace("// Domain:", f"// Plate length L = {L:g} m (L/D = {ld:g}), tip at x = {x_tip:g}\n// Domain:", 1)
    open(bm, "w").write(s)
    subprocess.run("blockMesh > log.blockMesh 2>&1 && checkMesh > log.checkMesh 2>&1",
                   shell=True, cwd=cfd, check=True)
    chk = open(os.path.join(cfd, "log.checkMesh")).read()
    ok = "Mesh OK." in chk
    ncell = re.search(r"cells:\s+(\d+)", chk).group(1)
    nonorth = re.search(r"Mesh non-orthogonality Max: ([\d.]+)", chk).group(1)
    skew = re.search(r"Max skewness = ([\d.]+)", chk).group(1)
    # flag mesh -----------------------------------------------------------
    R, YC, XC = mc.R, mc.YC, mc.XC
    root = lambda y: XC + (max(R * R - (y - YC) ** 2, 0.0)) ** 0.5
    rx = re.compile(r"^(\s*\d+\s+)(-?\d+\.\d+(?:[eE][-+]?\d+)?)(\s+)(-?\d+\.\d+(?:[eE][-+]?\d+)?)(.*)$")
    fl = os.path.join(c, "CSM/flag.mdpa")
    out, inn, xmax = [], False, -1.0
    for ln in open(fl):
        st = ln.strip()
        if st in ("Begin Nodes", "End Nodes"):
            inn = st == "Begin Nodes"
            out.append(ln)
            continue
        m = rx.match(ln) if inn else None
        if m:
            p, xs, sp, ys, sfx = m.groups()
            x, y = float(xs), float(ys)
            x1 = root(y) + (x - root(y)) * (x_tip - root(y)) / (X_TIP_REF - root(y))
            xmax = max(xmax, x1)
            out.append(f"{p}{x1:.12f}{sp}{ys}{sfx}\n")
        else:
            out.append(ln)
    assert abs(xmax - x_tip) < 1e-6, (xmax, x_tip)
    open(fl, "w").write("".join(out))
    # material, tip monitor, bookkeeping ----------------------------------
    E = mc.young(hd * 0.1, up) * (L / L_REF) ** 4
    mp = os.path.join(c, "CSM/StructuralMaterials.json")
    mat = json.load(open(mp))
    mat["properties"][0]["Material"]["Variables"]["YOUNG_MODULUS"] = round(E, 1)
    json.dump(mat, open(mp, "w"), indent=2)
    pp_f = os.path.join(c, "CSM/ProjectParameters.json")
    pp = json.load(open(pp_f))
    pp["processes"]["tip_monitor_process_list"][0]["Parameters"]["tip_point"] = [x_tip, 0.2, 0.0]
    json.dump(pp, open(pp_f, "w"), indent=2)
    return dict(E_Pa=round(E, 1), cells=ncell, mesh_ok=ok,
                max_nonorth=nonorth, max_skew=skew, H3=h3)


# the job script of the newest L/D = 3.5 cases (self-healing restart loop);
# make_case copies the older templates/job.sl
JOB_SRC = os.path.join(PB, "cases", "h0p25_UP27p5", "job.sl")


def set_job(c, new):
    js = re.sub(r"--job-name=\S+", f"--job-name={new}", open(JOB_SRC).read())
    with open(os.path.join(c, "job.sl"), "w") as f:
        f.write(js)
    os.chmod(os.path.join(c, "job.sl"), 0o755)


def main(batch=None):
    os.makedirs(mc.CASES, exist_ok=True)
    rows = []
    for ld in ((5.0,) if batch else LD):
        for hd, up, cl, why in (BATCH[batch] if batch else RUNS):
            info = mc.make_case(hd, up, 1, why)             # L/D = 3.5 case
            base = info["case"]
            # make_case rounds h/D to 2 decimals (0.775 -> h0p78); keep the
            # L/D = 3.5 package's names (h0p775_UP10)
            hs = f"{hd:.2f}" if round(hd, 2) == hd else f"{hd:g}"
            new = f"h{hs}_UP{up:g}".replace(".", "p") + f"_{ld_tag(ld)}"
            c = os.path.join(mc.CASES, new)
            os.rename(os.path.join(mc.CASES, base), c)
            p = patch_length(c, hd, up, ld)
            set_job(c, new)
            row = dict(case=new, h_over_D=hd, U_p_star=up, E_Pa=p["E_Pa"],
                       L_over_D=ld, f_n_Hz=round(1.0 / (up * 0.1), 4),
                       priority=batch if batch else (1 if ld == 2.0 else 2),
                       purpose=f"L/D = {ld:g}; {why}; C_L,rms(L/D=3.5) = "
                               + ("not run" if cl is None else f"{cl:g}"),
                       cells=p["cells"], mesh_ok=p["mesh_ok"],
                       max_nonorth=p["max_nonorth"], max_skew=p["max_skew"])
            json.dump(row, open(os.path.join(c, "case_info.json"), "w"), indent=2)
            rows.append(row)
            print(f"{new:22s} E={p['E_Pa']:13.1f} Pa  H3={p['H3']:3d}  cells={p['cells']}  "
                  f"{'Mesh OK' if p['mesh_ok'] else 'MESH FAILED'}  "
                  f"nonOrth={p['max_nonorth']}  skew={p['max_skew']}", flush=True)
    with open(os.path.join(HERE, "cases.csv"), "a" if batch else "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        if not batch:
            w.writeheader()
        w.writerows(rows)
    bad = [r["case"] for r in rows if not r["mesh_ok"]]
    print("\nALL MESHES OK" if not bad else f"\nMESH PROBLEMS: {bad}")


if __name__ == "__main__":
    if sys.argv[1:] == ["--jobs-only"]:          # refresh job.sl of built cases
        for d in sorted(os.listdir(mc.CASES)):
            set_job(os.path.join(mc.CASES, d), d)
            print("job.sl", d)
    else:
        a = sys.argv[1:]
        main(batch=int(a[0][len("--batch"):]) if a and a[0].startswith("--batch") else None)
