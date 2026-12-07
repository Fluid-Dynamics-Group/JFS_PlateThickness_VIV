"""Where the files used by the scripts of this repository are.

The scripts were written on the authors' workstation and still name each file by
its original absolute path, so every path can be traced back to the archived
data. They pass that path through P(), which returns where the file is here:

  * inside this repository, if it is part of it (or of the Zenodo figure data,
    which unpacks into 04_figures/src);
  * otherwise under $JFS_DATA, the raw-simulation-output deposit
    (default: <repository>/data), keeping the original layout:
        /media/iman/<disk>/rest  ->  $JFS_DATA/<disk>/rest
        /home/iman/rest          ->  $JFS_DATA/home/rest

Nothing is rewritten on disk.  Use in a script:

    from paths import P
    PUB = P("/home/iman/publication")

Run `python3 paths.py` to list the mapping and check the folders it points to.
"""
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parent
FIG_SRC = ROOT / "04_figures" / "src"
DATA = Path(os.environ.get("JFS_DATA", ROOT / "data"))

# original prefix -> folder in this repository (longest prefix wins)
REPO = {
    "/home/iman/publication": FIG_SRC / "publication",
    "/home/iman/FELICS/FELiCS/workDir": ROOT / "02_cases" / "lsa_felics_v3",
    "/media/iman/Expansion/ubuntu_system/pronghorn_boundary": FIG_SRC / "stability_map" / "LD3p5_map",
    "/media/iman/Expansion/ubuntu_system/pronghorn_boundary_LD": FIG_SRC / "stability_map" / "LD5_results",
    "/home/iman/pronghorn_boundary_LD_build/map": FIG_SRC / "stability_map" / "LD5_map",
}
_ORDER = sorted(REPO, key=len, reverse=True)


def _raw(p):
    if p.startswith("/media/iman/"):
        return str(DATA / p[len("/media/iman/"):])
    if p.startswith("/home/iman/"):
        return str(DATA / "home" / p[len("/home/iman/"):])
    return p


def P(original):
    """Location of `original` (an absolute path on the authors' workstation)."""
    p = os.fspath(original)
    for old in _ORDER:
        if p == old or p.startswith(old + "/"):
            here = str(REPO[old]) + p[len(old):]
            # part of the repository: the file/folder exists here, or it is an
            # output written next to existing files
            if os.path.exists(here) or os.path.isdir(os.path.dirname(here.rstrip("/"))):
                return here
            break
    return _raw(p)


if __name__ == "__main__":
    print(f"repository: {ROOT}")
    for old in _ORDER:
        print(f"  {old:58s} -> {REPO[old].relative_to(ROOT)}  {'ok' if REPO[old].is_dir() else 'MISSING'}")
    print(f"raw simulation output ($JFS_DATA): {DATA}  {'present' if DATA.is_dir() else '(not present: only the extraction scripts need it)'}")
