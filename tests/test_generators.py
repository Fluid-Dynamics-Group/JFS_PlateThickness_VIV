#!/usr/bin/env python3
"""Rebuild one case with each stability-map generator and compare it with the
case table recorded when the paper's runs were made.

    source <OpenFOAM 11>/etc/bashrc     # blockMesh + checkMesh (optional, see below)
    python3 tests/test_generators.py

Builds, in a temporary folder:
  * L/D = 3.5: h/D = 0.50, U_p* = 35   (LD3p5/make_cases.py)
  * L/D = 5  : h/D = 0.50, U_p* = 35   (LD5/make_cases_LD.py)
and checks Young's modulus, cell count and "Mesh OK" against LD3p5/cases.csv and
LD5/cases.csv, and that each case folder holds every file its job script needs.
Without blockMesh on PATH only the files and Young's modulus are checked (the
mesh steps are reported as SKIPPED).  Prints PASS or FAIL; exit code 0 = PASS.
"""
import csv, importlib, json, os, shutil, sys, tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
GEN = os.path.join(ROOT, "02_cases", "fsi_coconut_of11_kratos104", "stability_map_generators")
HAVE_OF = shutil.which("blockMesh") is not None and shutil.which("checkMesh") is not None
fails = []


def check(cond, msg):
    print(("  ok    " if cond else "  FAIL  ") + msg)
    if not cond:
        fails.append(msg)


def recorded(table, case):
    for r in csv.DictReader(open(table)):
        if r["case"] == case:
            return r
    raise KeyError(case)


def files_present(c):
    need = ["CFD/system/blockMeshDict", "CFD/system/controlDict", "CFD/0/U", "CSM/flag.mdpa",
            "CSM/ProjectParameters.json", "CSM/StructuralMaterials.json",
            "CSM/apply_initial_kick_process.py", "CSM/tip_monitor_process.py",
            "parameters.json", "run_simulation.py", "purge_postprocessing.sh", "job.sl"]
    miss = [f for f in need if not os.path.exists(os.path.join(c, f))]
    check(not miss, f"{os.path.basename(c)}: all case files present" + (f" (missing {miss})" if miss else ""))
    return miss


tmp = tempfile.mkdtemp(prefix="jfs_gen_test_")
os.environ["CASES_DIR"] = os.path.join(tmp, "cases")
try:
    if not HAVE_OF:
        import subprocess
        real_run = subprocess.run

        def fake_run(cmd, *a, **k):          # stand-in for blockMesh/checkMesh
            cwd = k.get("cwd", ".")
            open(os.path.join(cwd, "log.checkMesh"), "w").write(
                "cells: 0\nMesh non-orthogonality Max: 0\nMax skewness = 0\nSKIPPED\n")
            class R: returncode = 0
            return R()
        subprocess.run = fake_run

    sys.path.insert(0, os.path.join(GEN, "LD3p5"))
    mc = importlib.import_module("make_cases")
    mc.CASES = os.environ["CASES_DIR"]
    os.makedirs(mc.CASES, exist_ok=True)

    print("L/D = 3.5 generator: h0p50_UP35")
    info = mc.make_case(0.5, 35, 1, "test")
    ref = recorded(os.path.join(GEN, "LD3p5", "cases.csv"), "h0p50_UP35")
    c = os.path.join(mc.CASES, "h0p50_UP35")
    files_present(c)
    E = json.load(open(os.path.join(c, "CSM/StructuralMaterials.json")))["properties"][0]["Material"]["Variables"]["YOUNG_MODULUS"]
    check(abs(E - float(ref["E_Pa"])) < 0.2, f"E = {E} Pa (recorded {ref['E_Pa']})")
    if HAVE_OF:
        check(info["cells"] == ref["cells"], f"cells = {info['cells']} (recorded {ref['cells']})")
        check(info["mesh_ok"], "checkMesh: Mesh OK")
    else:
        print("  SKIPPED mesh checks (blockMesh not on PATH: source OpenFOAM 11 to include them)")

    print("L/D = 5 generator: h0p50_UP35_LD5")
    sys.path.insert(0, os.path.join(GEN, "LD5"))
    ld = importlib.import_module("make_cases_LD")
    ld.mc.CASES = mc.CASES
    info = mc.make_case(0.5, 35, 1, "test")
    c5 = os.path.join(mc.CASES, "h0p50_UP35_LD5")
    os.rename(os.path.join(mc.CASES, "h0p50_UP35"), c5)
    p = ld.patch_length(c5, 0.5, 35, 5.0)
    ld.set_job(c5, "h0p50_UP35_LD5")
    ref = recorded(os.path.join(GEN, "LD5", "cases.csv"), "h0p50_UP35_LD5")
    files_present(c5)
    check(abs(p["E_Pa"] - float(ref["E_Pa"])) < 0.2, f"E = {p['E_Pa']} Pa (recorded {ref['E_Pa']})")
    if HAVE_OF:
        check(p["cells"] == ref["cells"], f"cells = {p['cells']} (recorded {ref['cells']})")
        check(p["mesh_ok"], "checkMesh: Mesh OK")
    else:
        print("  SKIPPED mesh checks")

    for g in ("LD3p5", "LD5"):
        for f in ("cluster_env.sh", "tools/prepare_restart.py"):
            check(os.path.exists(os.path.join(GEN, g, f)), f"{g}/{f} (used by job.sl) present")
finally:
    shutil.rmtree(tmp, ignore_errors=True)

print("\nPASS" if not fails else f"\nFAIL ({len(fails)} checks)")
sys.exit(1 if fails else 0)
