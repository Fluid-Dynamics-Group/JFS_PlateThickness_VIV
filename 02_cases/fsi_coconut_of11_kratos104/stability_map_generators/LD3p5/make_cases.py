#!/usr/bin/env python3
"""Generate the FSI cases on the stable/unstable boundary of the (U_p*, h/D) map
for Pronghorn.

Every case is the local t03d U_p* sweep setup (make_UPstar_sweep.py,
turek/t03d_UP35) with two things changed:

  * plate thickness h: fluid blockMesh (same topology and cell count, 26 109)
    and Kratos flag mesh (same 174 x 14 quads) rebuilt for h;
  * Young's modulus for the target U_p*:
        E = 6.390952e8 (0.03 / h)^2 / U_p*^2   [Pa]
    (clamped-free first mode, lambda1 = 1.875, rho_s = 10000, L = 0.35, D = 0.1).

Unchanged: OpenFOAM 11 coconut_foamRun <-> Kratos 10.4 (kratos_structure.v104)
through CoCoNuT IQN-ILS (omega 0.01, q 10), dt = 1e-4, 1 mm raised-cosine kick
released at t = 4 s with the inlet ramp, 20 s of flow, restart every 0.1 s.
For h/D = 0.3 the t03d meshes are used verbatim.

Run with OpenFOAM 11 sourced (blockMesh + checkMesh verify every mesh):
    source /opt/openfoam11/etc/bashrc && python3 make_cases.py
"""
import csv, json, math, os, re, shutil, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
TUREK = os.path.join(HERE, "..", "..", "turek")            # 02_cases/fsi_coconut_of11_kratos104/turek
SETUP = os.path.join(TUREK, "setup_files")
TEMPLATE = os.path.join(TUREK, "t03d_UP35")                  # the h/D = 0.3, U_p* = 35 case
CASES = os.environ.get("CASES_DIR", os.path.join(HERE, "cases"))

R, XC, YC = 0.05, 0.2, 0.2
N_SUB = 6                       # CFD subdomains; job asks for N_SUB + 2 cores
DT, N_STEPS, SAVE = 1.0e-4, 200000, 1000

# (h/D, U_p*, priority, purpose).  Boundary estimate U_p*,c = 27.5 sqrt(h/0.3)
# (constant K_B through the bracketed onset at h/D = 0.3, U_p* 25|30):
#   h/D 0.25 -> 25.1   0.4 -> 31.8   0.5 -> 35.5   0.6 -> 38.9   0.7 -> 42.0
# Priority 1 brackets the estimate on every row; priority 2 widens/tightens it.
RUNS = [
    (0.25, 20, 1, "bracket, below estimate"),
    (0.25, 25, 1, "on estimate"),
    (0.25, 30, 1, "bracket, above estimate"),
    (0.25, 15, 2, "stiff side"),
    (0.30, 27.5, 1, "refine the one bracketed onset (25 | 30)"),
    (0.40, 30, 1, "bracket, below estimate"),
    (0.40, 35, 1, "bracket, above estimate"),
    (0.40, 25, 2, "stiff side"),
    (0.40, 40, 2, "flutter side"),
    (0.50, 30, 1, "bracket, below estimate"),
    (0.50, 35, 1, "on estimate"),
    (0.50, 40, 1, "bracket, above estimate"),
    (0.50, 25, 2, "stiff side"),
    (0.50, 45, 2, "flutter side"),
    (0.60, 35, 1, "bracket, below estimate"),
    (0.60, 40, 1, "on estimate"),
    (0.60, 45, 1, "bracket, above estimate"),
    (0.60, 30, 2, "stiff side"),
    (0.60, 50, 2, "flutter side"),
    (0.70, 40, 1, "bracket, below estimate"),
    (0.70, 45, 1, "bracket, above estimate"),
    (0.70, 35, 2, "stiff side"),
    (0.70, 50, 2, "flutter side"),
    (0.70, 15, 2, "stiff check next to the rigid steady band"),
]


def young(h, up):
    return 6.390952e8 * (0.03 / h) ** 2 / up ** 2


def kb(h, up):
    return 0.644 * (h / 0.03) * (25.0 / up) ** 2


def name(hd, up):
    return f"h{hd:.2f}_UP{up:g}".replace(".", "p")


# ------------------------------------------------------------ fluid mesh ----
def circ(theta):
    return XC + R * math.cos(theta), YC + R * math.sin(theta)


def block_mesh_dict(h, off_deg=24.0):
    """t03d blockMeshDict with the plate at y = 0.2 -/+ h/2.  Changed: plate
    edge vertices, the plate-root vertices on the cylinder, the two cylinder
    vertices next to the root (28/39, moved away only if the root comes within
    24 deg of them), the arcs through those points, and the outer arcs 9-30 /
    38-42 (shifted with h/2 exactly as between the 0.1D and 0.3D templates)."""
    s = open(os.path.join(SETUP, "openfoam2d_t03d/system/blockMeshDict")).read()
    a = h / 2.0
    th_j = math.asin(a / R)                          # root angle below/above axis
    xj = XC + math.sqrt(R * R - a * a)
    th28 = max(math.radians(50.77), th_j + math.radians(off_deg))
    x28, y28 = circ(-th28)
    x39, y39 = circ(+th28)
    rep = [
        (r"\(0\.231623 0\.16127 \$f\)", f"({x28:.6f} {y28:.6f} $f)"),
        (r"\(0\.231623 0\.16127 \$b\)", f"({x28:.6f} {y28:.6f} $b)"),
        (r"\(0\.231623 0\.238730 \$f\)", f"({x39:.6f} {y39:.6f} $f)"),
        (r"\(0\.231623 0\.238730 \$b\)", f"({x39:.6f} {y39:.6f} $b)"),
        (r"0\.247697 0\.185", f"{xj:.6f} {YC - a:.6f}"),
        (r"0\.247697 0\.215", f"{xj:.6f} {YC + a:.6f}"),
        (r" 0\.185 ", f" {YC - a:.6f} "),
        (r" 0\.215 ", f" {YC + a:.6f} "),
    ]
    for p, r in rep:
        s, n = re.subn(p, r, s)
        assert n > 0, p
    # outer ring arcs 9-30 (below the plate) and 38-42 (above): chord midpoint
    # plus the bulge they have in the reference 0.2D mesh (a shift with h/2, as
    # between the 0.1D/0.3D templates, bends these edges badly for thick plates)
    xb = 0.5 * (0.280474 + 0.299528) + 0.003143
    yb = 0.5 * (0.119526 + YC - a) + 0.004212
    xt = 0.5 * (0.280474 + 0.299528) + 0.001755
    yt = 0.5 * (0.280474 + YC + a) + 0.000471
    xm, ym = circ(-(th28 + th_j) / 2)
    xn, yn = circ(+(th28 + th_j) / 2)
    arcs = {
        r"arc 9 30 \([^)]*\$f\)": f"arc 9 30 ({xb:.6f} {yb:.6f} $f)",
        r"arc 11 32 \([^)]*\$b\)": f"arc 11 32 ({xb:.6f} {yb:.6f} $b)",
        r"arc 28 31 \([^)]*\$f\)": f"arc 28 31 ({xm:.6f} {ym:.6f} $f)",
        r"arc 29 33 \([^)]*\$b\)": f"arc 29 33 ({xm:.6f} {ym:.6f} $b)",
        r"arc 39 43 \([^)]*\$f\)": f"arc 39 43 ({xn:.6f} {yn:.6f} $f)",
        r"arc 41 45 \([^)]*\$b\)": f"arc 41 45 ({xn:.6f} {yn:.6f} $b)",
        r"arc 38 42 \([^)]*\$f\)": f"arc 38 42 ({xt:.6f} {yt:.6f} $f)",
        r"arc 40 44 \([^)]*\$b\)": f"arc 40 44 ({xt:.6f} {yt:.6f} $b)",
    }
    for p, r in arcs.items():
        s, n = re.subn(p, r, s)
        assert n == 1, p
    # arcs 24-28 / 26-29 (0.2 0.15) and 25-39 / 27-41 (0.2 0.25) stay valid:
    # both lie on the circle between their end points for every h used here
    s = re.sub(r"// Plate thickness:.*\n", f"// Plate thickness: h = {h:g} m (h/D = {h / 0.1:g}), "
               f"plate y range: [{YC - a:.6f}, {YC + a:.6f}]\n", s)
    s = re.sub(r"// Inner cylinder vertex x = .*\n",
               f"// Plate-root vertex x = 0.2 + sqrt(0.05^2 - {a:g}^2) = {xj:.6f}; "
               f"cylinder vertices 28/39 at -/+{math.degrees(th28):.2f} deg\n", s)
    return s


# ------------------------------------------------------------ solid mesh ----
def flag_mdpa(h):
    """Base 0.2D Kratos flag (h = 0.02) mapped to thickness h: y scaled about
    the axis; x redistributed along the plate between the (thickness-dependent)
    root on the cylinder and the free end at x = 0.6, keeping each node's
    fractional position, so the first element is not stretched."""
    src = os.path.join(SETUP, "kratos_structure2d/flag.mdpa")
    a0, a1 = 0.01, h / 2.0
    root = lambda y: XC + math.sqrt(max(R * R - (y - YC) ** 2, 0.0))
    out, inn = [], False
    rx = re.compile(r"^(\s*\d+\s+)(-?\d+\.\d+(?:[eE][-+]?\d+)?)\s+(-?\d+\.\d+(?:[eE][-+]?\d+)?)\s+(-?\d+\.\d+(?:[eE][-+]?\d+)?)(.*)$")
    for ln in open(src):
        st = ln.strip()
        if st == "Begin Nodes":
            inn = True; out.append(ln); continue
        if st == "End Nodes":
            inn = False; out.append(ln); continue
        m = rx.match(ln) if inn else None
        if m:
            p, xs, ys, zs, sfx = m.groups()
            x, y, z = float(xs), float(ys), float(zs)
            y1 = YC + (y - YC) * a1 / a0
            f = (x - root(y)) / (0.6 - root(y))
            x1 = root(y1) + f * (0.6 - root(y1))
            out.append(f"{p}{x1:.12f}\t {y1:.12f}\t {z:.12f}{sfx}\n")
        else:
            out.append(ln)
    return "".join(out)


# ------------------------------------------------------------ one case ------
def make_case(hd, up, pr, why):
    h = hd * 0.1
    c = os.path.join(CASES, name(hd, up))
    if os.path.exists(c):
        shutil.rmtree(c)
    os.makedirs(c)
    # CFD
    cfd = os.path.join(c, "CFD")
    shutil.copytree(os.path.join(SETUP, "openfoam2d_t03d"), cfd)
    if abs(hd - 0.3) > 1e-9:
        open(os.path.join(cfd, "system/blockMeshDict"), "w").write(block_mesh_dict(h))
    dp = os.path.join(cfd, "system/decomposeParDict")
    t = open(dp).read().replace("numberOfSubdomains   2;", f"numberOfSubdomains   {N_SUB};")
    open(dp, "w").write(t)
    cd = os.path.join(cfd, "system/controlDict")
    t = open(cd).read().replace("writeInterval   20;", "writeInterval   1000;") \
                      .replace("endTime         6;", "endTime         1e15;")
    open(cd, "w").write(t)
    subprocess.run("blockMesh > log.blockMesh 2>&1 && checkMesh > log.checkMesh 2>&1",
                   shell=True, cwd=cfd, check=True)
    chk = open(os.path.join(cfd, "log.checkMesh")).read()
    ok = "Mesh OK." in chk
    ncell = re.search(r"cells:\s+(\d+)", chk).group(1)
    nonorth = re.search(r"Mesh non-orthogonality Max: ([\d.]+)", chk).group(1)
    skew = re.search(r"Max skewness = ([\d.]+)", chk).group(1)
    # CSM
    csm = os.path.join(c, "CSM")
    shutil.copytree(os.path.join(SETUP, "kratos_structure2d_t03d"), csm)
    if abs(hd - 0.3) > 1e-9:
        open(os.path.join(csm, "flag.mdpa"), "w").write(flag_mdpa(h))
    E = young(h, up)
    mat = json.load(open(os.path.join(TEMPLATE, "CSM/StructuralMaterials.json")))
    v = mat["properties"][0]["Material"]["Variables"]
    v["YOUNG_MODULUS"] = round(E, 1)
    json.dump(mat, open(os.path.join(csm, "StructuralMaterials.json"), "w"), indent=2)
    # fresh-start Kratos settings: the setup_files template plus the two changes
    # make_UPstar_sweep.py makes (VTK every 0.1 s, 1 mm kick).  Not the running
    # case's file: that one has been switched to load a restart.  Everything
    # else (restart saving, interface lists, time step, end time) CoCoNuT adds.
    pp = json.load(open(os.path.join(SETUP, "kratos_structure2d_t03d/ProjectParameters.json")))
    pp["output_processes"]["vtk_output"][0]["Parameters"]["output_interval"] = 1000
    pp["processes"]["initial_conditions_process_list"] = json.load(
        open(os.path.join(TEMPLATE, "CSM/ProjectParameters.json")))["processes"]["initial_conditions_process_list"]
    # readable tip log in the case directory (tip_displacement.log), every 0.01 s
    pp["processes"]["tip_monitor_process_list"] = [{
        "python_module": "tip_monitor_process",
        "process_name": "TipMonitorProcess",
        "Parameters": {"model_part_name": "Structure", "tip_point": [0.6, 0.2, 0.0],
                       "interval": 0.01, "release_time": 4.0, "flag_mm": 5.0,
                       "file": "../tip_displacement.log"}}]
    json.dump(pp, open(os.path.join(csm, "ProjectParameters.json"), "w"), indent=2)
    shutil.copy(os.path.join(TEMPLATE, "CSM/apply_initial_kick_process.py"), csm)
    shutil.copy(os.path.join(HERE, "templates", "tip_monitor_process.py"), csm)
    # coupling
    par = json.load(open(os.path.join(TEMPLATE, "parameters.json")))
    par["settings"].update(timestep_start=0, number_of_timesteps=N_STEPS,
                           delta_t=DT, save_restart=SAVE)
    json.dump(par, open(os.path.join(c, "parameters.json"), "w"), indent=2)
    shutil.copy(os.path.join(TEMPLATE, "run_simulation.py"), c)
    shutil.copy(os.path.join(HERE, "templates", "purge_postprocessing.sh"), c)
    js = open(os.path.join(HERE, "templates", "job.sl")).read()
    js = js.replace("--job-name=fsi_CASE", f"--job-name={name(hd, up)}")
    open(os.path.join(c, "job.sl"), "w").write(js)
    os.chmod(os.path.join(c, "job.sl"), 0o755)
    info = dict(case=name(hd, up), h_over_D=hd, U_p_star=up, E_Pa=round(E, 1),
                K_B=round(kb(h, up), 4), f_n_Hz=round(1.0 / (up * 0.1), 4),
                priority=pr, purpose=why, cells=ncell, mesh_ok=ok,
                max_nonorth=nonorth, max_skew=skew)
    json.dump(info, open(os.path.join(c, "case_info.json"), "w"), indent=2)
    return info


if __name__ == "__main__":
    os.makedirs(CASES, exist_ok=True)
    rows = []
    for hd, up, pr, why in RUNS:
        i = make_case(hd, up, pr, why)
        rows.append(i)
        print(f"{i['case']:14s} P{pr}  E={i['E_Pa']/1e6:7.4f} MPa  K_B={i['K_B']:.3f}  "
              f"cells={i['cells']}  {'Mesh OK' if i['mesh_ok'] else 'MESH FAILED'}  "
              f"nonOrth={i['max_nonorth']}  skew={i['max_skew']}")
    with open(os.path.join(CASES, "cases.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
    bad = [r["case"] for r in rows if not r["mesh_ok"]]
    print("\nALL MESHES OK" if not bad else f"\nMESH PROBLEMS: {bad}")
