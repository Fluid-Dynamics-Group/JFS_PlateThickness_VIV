#!/usr/bin/env python3
"""In-vacuo first bending frequency of the flexible plate (Kratos 10.4 eigenvalue
analysis) compared with the beam-theory frequency that defines U_p* in the paper.

    python3 tests/test_plate_frequency.py          # Python with Kratos 10.4 (INSTALL.md)

The case generators set Young's modulus from the clamped-free Euler-Bernoulli
beam with the plain modulus E:
    f_n,p = (1.875^2 / 2 pi) sqrt(E h^2 / (12 rho_s L^4)),  U_p* = U / (f_n,p D),
i.e. E = 6.390952e8 (0.03/h)^2 / U_p*^2 Pa for L = 0.35 m, rho_s = 10 000 kg/m^3.
Kratos models the plate in plane strain (LinearElasticPlaneStrain2DLaw, nu = 0.4),
whose bending stiffness is E/(1 - nu^2), so its first frequency should be about
1/sqrt(1 - nu^2) = 1.091 times f_n,p (less a little for shear and the finite root).

Thicker plates are short for their thickness (L/h = 4.5 at h/D = 0.775), so shear
deformation lowers their frequency: f_FE / f_n,p falls from 1.10 at h/D = 0.1 to 0.99
at h/D = 0.775.  U_p* in the paper is the beam-theory value; this test documents the
FE/beam ratio for every plate thickness of the stability map (plate mesh built exactly
as the case generator builds it) and checks it against tests/reference/plate_frequency.csv
(within 0.5 %).  Prints the table and PASS or FAIL.  Under a minute.
"""
import json, os, shutil, sys, tempfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
GEN = os.path.join(ROOT, "02_cases", "fsi_coconut_of11_kratos104", "stability_map_generators", "LD3p5")
sys.path.insert(0, GEN)
import make_cases as mc                                                     # noqa: E402

import KratosMultiphysics as KM                                             # noqa: E402
import KratosMultiphysics.StructuralMechanicsApplication as SMA             # noqa: E402
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis  # noqa: E402

KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
U, D, NU = 1.0, 0.1, 0.4
THICKNESS = [0.1, 0.2, 0.25, 0.3, 0.4, 0.5, 0.6, 0.7, 0.775]   # h/D of the map
UP = 35.0                                                       # any U_p*: f scales with sqrt(E)


def first_frequency(csm_dir):
    work = tempfile.mkdtemp(prefix="jfs_eig_")
    for f in ("flag.mdpa", "StructuralMaterials.json"):
        shutil.copy(os.path.join(csm_dir, f), work)
    fsi = json.load(open(os.path.join(csm_dir, "ProjectParameters.json")))
    cwd = os.getcwd()
    os.chdir(work)
    try:
        params = {
            "problem_data": {"problem_name": "eig", "parallel_type": "OpenMP", "echo_level": 0,
                             "start_time": 0.0, "end_time": 1.0},
            "solver_settings": {
                "solver_type": "eigen_value", "model_part_name": "Structure", "domain_size": 2,
                "echo_level": 0, "model_import_settings": {"input_type": "mdpa", "input_filename": "flag"},
                "material_import_settings": {"materials_filename": "StructuralMaterials.json"},
                "time_stepping": {"time_step": 1.0}, "rotation_dofs": False,
                "eigensolver_settings": {"solver_type": "spectra_sym_g_eigs_shift", "number_of_eigenvalues": 3,
                                         "normalize_eigenvectors": True, "max_iteration": 2000, "echo_level": 0}},
            "processes": {"constraints_process_list": fsi["processes"]["constraints_process_list"]},
            "output_processes": {}}
        model = KM.Model()
        StructuralMechanicsAnalysis(model, KM.Parameters(json.dumps(params))).Run()
        lam = np.array(model["Structure"].ProcessInfo[SMA.EIGENVALUE_VECTOR])
        return float(np.sqrt(np.abs(lam)).min() / (2 * np.pi))
    finally:
        os.chdir(cwd)
        shutil.rmtree(work, ignore_errors=True)


def csm_for(hd, up):
    """CSM folder exactly as make_cases.make_case builds it (meshes, E), without the fluid."""
    h = hd * 0.1
    d = tempfile.mkdtemp(prefix="jfs_csm_")
    csm = os.path.join(d, "CSM")
    shutil.copytree(os.path.join(mc.SETUP, "kratos_structure2d_t03d"), csm)
    if abs(hd - 0.3) > 1e-9:
        open(os.path.join(csm, "flag.mdpa"), "w").write(mc.flag_mdpa(h))
    mat = json.load(open(os.path.join(mc.TEMPLATE, "CSM/StructuralMaterials.json")))
    mat["properties"][0]["Material"]["Variables"]["YOUNG_MODULUS"] = round(mc.young(h, up), 1)
    json.dump(mat, open(os.path.join(csm, "StructuralMaterials.json"), "w"), indent=2)
    return d, csm


REF = {float(a): float(b) for a, b in (l.split(",") for l in open(os.path.join(ROOT, "tests", "reference", "plate_frequency.csv"))
                                       if l.strip() and not l.startswith("#"))}
fails = []
print(f"{'h/D':>6} {'E [Pa]':>12} {'f_n,p beam':>11} {'f_FE':>9} {'f_FE/f_n,p':>10} {'U_p* (FE)':>10}")
for hd in THICKNESS:
    d, csm = csm_for(hd, UP)
    try:
        f_beam = U / (UP * D)
        f_fe = first_frequency(csm)
    finally:
        shutil.rmtree(d, ignore_errors=True)
    r = f_fe / f_beam
    ok = abs(r / REF[hd] - 1) < 0.005
    if not ok:
        fails.append(hd)
    print(f"{hd:6.3f} {mc.young(hd * 0.1, UP):12.1f} {f_beam:11.4f} {f_fe:9.4f} {r:10.4f} {UP / r:10.2f}  {'ok' if ok else f'DIFFERS from reference {REF[hd]}'}")

# the complete flexible case of the repository (h/D = 0.3, U_p* = 35)
full = os.path.join(ROOT, "02_cases", "full_cases", "flexible_h0.3D_UPs35_coconut_of11_kratos104", "CSM")
f_fe = first_frequency(full)
r = f_fe * UP * D / U
print(f"\nfull case (h/D = 0.3, U_p* = 35): f_FE = {f_fe:.4f} Hz, f_n,p = {U / (UP * D):.4f} Hz, "
      f"ratio {r:.4f} (plane-strain beam: {1 / np.sqrt(1 - NU ** 2):.4f}); U_p* from f_FE = {UP / r:.2f}")
if abs(r / REF[0.3] - 1) > 0.005:
    fails.append("full case")
print("\nPASS" if not fails else f"\nFAIL {fails}")
sys.exit(1 if fails else 0)
