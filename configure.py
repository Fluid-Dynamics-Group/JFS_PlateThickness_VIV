#!/usr/bin/env python3
"""Relocate the absolute paths used on the authors' workstation.

The scripts were run on one workstation and keep their original absolute
paths (so that every path can be traced back to the archived data).  This
script rewrites those prefixes, in place, to wherever this package was unpacked.

    python3 configure.py                      # figure paths -> 04_figures/src/...
    python3 configure.py --raw-data /data/jfs # also map raw-simulation paths

Mapping
  /home/iman/publication                  -> <pkg>/04_figures/src/publication
  /home/iman/FELICS/FELiCS/workDir        -> <pkg>/04_figures/src/FELiCS_workDir
  /home/iman/pronghorn_boundary_LD_build  -> <pkg>/04_figures/src/pronghorn_boundary_LD_build
  /media/iman/Expansion/ubuntu_system     -> <pkg>/04_figures/src/hdd_ubuntu_system
and, with --raw-data DIR, every other /media/iman/<disk> and /home/iman prefix
-> DIR/<disk> and DIR/home (the layout of the raw-data deposit).

Running it twice is harmless.  `--undo` restores the original prefixes.
"""
import argparse
import os
import re

PKG = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(PKG, "04_figures", "src")
FIG_MAP = [
    ("/home/iman/publication", os.path.join(SRC, "publication")),
    ("/home/iman/FELICS/FELiCS/workDir", os.path.join(SRC, "FELiCS_workDir")),
    ("/home/iman/pronghorn_boundary_LD_build", os.path.join(SRC, "pronghorn_boundary_LD_build")),
    ("/media/iman/Expansion/ubuntu_system", os.path.join(SRC, "hdd_ubuntu_system")),
]
EXT = (".py", ".sh", ".sl", ".json", ".md")


def files():
    for root, _, names in os.walk(PKG):
        for n in names:
            if n.endswith(EXT) and n != "configure.py":
                yield os.path.join(root, n)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw-data", help="root of the raw-simulation deposit")
    ap.add_argument("--undo", action="store_true")
    a = ap.parse_args()
    pairs = list(FIG_MAP)
    if a.raw_data:
        raw = os.path.abspath(a.raw_data)
        pairs += [("/media/iman/data", os.path.join(raw, "data")),
                  ("/media/iman/Expansion2", os.path.join(raw, "Expansion2")),
                  ("/media/iman/Expansion", os.path.join(raw, "Expansion")),
                  ("/home/iman", os.path.join(raw, "home"))]
    if a.undo:
        pairs = [(new, old) for old, new in pairs]
    # longest prefix first so nested prefixes are not split
    pairs.sort(key=lambda p: -len(p[0]))
    pat = re.compile("|".join(re.escape(o) for o, _ in pairs))
    lut = dict(pairs)
    n_files = n_sub = 0
    for f in files():
        try:
            txt = open(f, encoding="utf-8").read()
        except (UnicodeDecodeError, OSError):
            continue
        def sub(m):
            # never rewrite a path that already points into this package
            if not a.undo and m.string.startswith(PKG, m.start()):
                return m.group(0)
            return lut[m.group(0)]
        new, k = pat.subn(sub, txt)
        if k:
            open(f, "w", encoding="utf-8").write(new)
            n_files += 1
            n_sub += k
    print(f"rewrote {n_sub} paths in {n_files} files")


if __name__ == "__main__":
    main()
