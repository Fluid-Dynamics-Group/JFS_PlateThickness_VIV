#!/usr/bin/env python3
"""Set parameters.json for a fresh start or for a restart from the newest
complete restart point, and remove the stale state after it.

A restart step N is complete when all three exist:
    case_restart_tsN.pickle
    CSM/Structure__restart_files/Structure_N.rest
    CFD/processor0/<N * dt>
The run is then continued for the remaining steps up to TOTAL_STEPS.  Stale
state (CFD time dirs, Kratos .rest files and pickles beyond N, the surface
postProcessing dirs) is deleted, as restart_clean.sh does locally.
Run from the case directory.
"""
import glob, json, os, re, shutil

TOTAL_STEPS = int(os.environ.get("TOTAL_STEPS", 200000))   # override: sbatch --export=ALL,TOTAL_STEPS=300000 job.sl

par = json.load(open("parameters.json"))
dt = par["settings"]["delta_t"]


def cfd_dir_for(n):
    t = n * dt
    for d in glob.glob("CFD/processor0/[0-9]*"):
        try:
            if abs(float(os.path.basename(d)) - t) < 0.5 * dt:
                return True
        except ValueError:
            pass
    return False


steps = sorted(int(re.search(r"ts(\d+)", p).group(1)) for p in glob.glob("case_restart_ts*.pickle"))
good = [n for n in steps
        if os.path.exists(f"CSM/Structure__restart_files/Structure_{n}.rest") and cfd_dir_for(n)]
if not good:
    par["settings"].update(timestep_start=0, number_of_timesteps=TOTAL_STEPS)
    json.dump(par, open("parameters.json", "w"), indent=2)
    print("fresh start: timestep_start = 0")
    raise SystemExit(0)

n = good[-1]
t = n * dt
if n >= TOTAL_STEPS:
    print(f"already complete (step {n})"); raise SystemExit(1)
for d in glob.glob("CFD/[0-9]*") + glob.glob("CFD/processor*/[0-9]*"):
    try:
        if float(os.path.basename(d)) > t + 0.5 * dt:
            shutil.rmtree(d)
    except ValueError:
        pass
for s in glob.glob("CFD/postProcessing/coconut_*/surface"):
    shutil.rmtree(s, ignore_errors=True)
for f in glob.glob("CSM/Structure__restart_files/Structure_*.rest"):
    k = re.search(r"Structure_(\d+)\.rest", f)
    if k and int(k.group(1)) > n:
        os.remove(f)
for f in glob.glob("case_restart_ts*.pickle"):
    if int(re.search(r"ts(\d+)", f).group(1)) > n:
        os.remove(f)
if os.path.exists("case_results.pickle") and not os.path.exists(f"case_results_ts{n}_backup.pickle"):
    shutil.copy("case_results.pickle", f"case_results_ts{n}_backup.pickle")
par["settings"].update(timestep_start=n, number_of_timesteps=TOTAL_STEPS - n)
json.dump(par, open("parameters.json", "w"), indent=2)
print(f"restart from step {n} (t = {t:g} s), {TOTAL_STEPS - n} steps to go")
