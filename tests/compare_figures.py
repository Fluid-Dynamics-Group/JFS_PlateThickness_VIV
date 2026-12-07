#!/usr/bin/env python3
"""Compare rebuilt figures with the submitted ones in figures/.

    python3 tests/compare_figures.py <build folder> [--tolerance PERCENT]   # default 1 %

For each line of tests/figure_list.txt: "identical file" (same bytes), else the share of
pixels that differ (PDF pages rendered at 150 dpi with pdftoppm).  A figure passes if it is
identical or if at most PERCENT of its pixels differ; prints PASS/FAIL.
"""
import hashlib, os, shutil, subprocess, sys, tempfile

import numpy as np
from PIL import Image

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
build = os.path.abspath(sys.argv[1])
tol = float(sys.argv[sys.argv.index("--tolerance") + 1]) if "--tolerance" in sys.argv else 1.0
md5 = lambda p: hashlib.md5(open(p, "rb").read()).hexdigest()


def pixels(p, tmp):
    if p.endswith(".pdf"):
        if not shutil.which("pdftoppm"):
            raise RuntimeError("pdftoppm (poppler-utils) is needed to compare PDF figures")
        out = os.path.join(tmp, hashlib.md5(p.encode()).hexdigest())
        subprocess.run(["pdftoppm", "-r", "150", "-png", "-singlefile", p, out], check=True)
        p = out + ".png"
    return np.asarray(Image.open(p).convert("RGB"))


fails = []
with tempfile.TemporaryDirectory() as tmp:
    for line in open(os.path.join(ROOT, "tests", "figure_list.txt")):
        if not line.strip() or line.startswith("#"):
            continue
        script, out, sub = line.split()
        name = os.path.splitext(os.path.basename(script))[0]
        new, ref = os.path.join(build, name, out), os.path.join(ROOT, "figures", sub, out)
        if not os.path.exists(new):
            print(f"  FAIL  {out}: not built"); fails.append(out); continue
        if md5(new) == md5(ref):
            print(f"  ok    {out}: identical file"); continue
        a, b = pixels(new, tmp), pixels(ref, tmp)
        if a.shape != b.shape:
            print(f"  FAIL  {out}: size {a.shape[1]}x{a.shape[0]} vs submitted {b.shape[1]}x{b.shape[0]}"); fails.append(out); continue
        d = (a != b).any(axis=2).mean() * 100
        ok = d <= tol
        print(f"  {'ok  ' if ok else 'FAIL'}  {out}: {'pixel-identical' if d == 0 else f'{d:.2f} % of pixels differ'}")
        if not ok:
            fails.append(out)
print("PASS" if not fails else f"FAIL: {fails}")
sys.exit(1 if fails else 0)
