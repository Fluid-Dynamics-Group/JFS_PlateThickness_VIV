#!/usr/bin/env python3
"""Run one figure script, writing its figures into OUTDIR (same file names) instead of
where the script normally saves them, and record which files it read.

    python3 tests/render_figure.py <figure script> <OUTDIR>

Writes OUTDIR/_trace.json (files read, files saved, error).  Exit code 0 = no error.
Used by tests/test_figures.sh and reproduce_figures.sh.
"""
import json, os, runpy, sys, traceback

script, outdir = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
os.makedirs(outdir, exist_ok=True)
opened = set()


def hook(ev, args):
    if ev == "open" and isinstance(args[0], (str, bytes, os.PathLike)):
        mode = args[1] if len(args) > 1 else "r"
        if not (isinstance(mode, str) and ("w" in mode or "a" in mode)):
            opened.add(os.path.abspath(os.fsdecode(args[0])))


sys.addaudithook(hook)
import matplotlib                                       # noqa: E402
matplotlib.use("Agg")
import matplotlib.figure as mf                          # noqa: E402
import PIL.Image as PI                                  # noqa: E402

saved = []
_savefig, _psave = mf.Figure.savefig, PI.Image.save


def savefig(self, fname, *a, **k):
    saved.append(str(fname))
    return _savefig(self, os.path.join(outdir, os.path.basename(str(fname))), *a, **k)


def psave(self, fp, *a, **k):
    if isinstance(fp, (str, os.PathLike)):
        saved.append(str(fp))
        fp = os.path.join(outdir, os.path.basename(str(fp)))
    return _psave(self, fp, *a, **k)


mf.Figure.savefig, PI.Image.save = savefig, psave
os.chdir(os.path.dirname(script))
sys.path.insert(0, os.path.dirname(script))
sys.argv = [script]
err = None
try:
    runpy.run_path(script, run_name="__main__")
except SystemExit:
    pass
except Exception:
    err = traceback.format_exc()
json.dump({"script": script, "opened": sorted(opened), "saved": saved, "err": err},
          open(os.path.join(outdir, "_trace.json"), "w"), indent=1)
if err:
    print(err, file=sys.stderr)
sys.exit(1 if err else 0)
