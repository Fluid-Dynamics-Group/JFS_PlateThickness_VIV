#!/usr/bin/env python3
"""
Step 1 of the flap-PCA pipeline: CoCoNuT case_results.pickle -> beam_field.npz

Rebuilds the ordered flap-surface point set and its displacement history, in the
same layout as the original 0.1D_base_flow/pca_analysis/beam_field.npz:

    X0  (P, 2)    undeformed surface coordinates, ordered as one open loop
                  Bottom(root->tip) + End(interior, bottom->top) + Top(tip->root)
    t   (K,)      time
    Ux  (K, P)    x-displacement
    Uy  (K, P)    y-displacement

The CoCoNuT interface carries the flag surface as a 2-layer extruded 2D mesh
(each (x, y) appears twice, at z = 0 and z = thickness), so the point set is
de-duplicated on (x, y) before ordering.  The two Top/Bottom corner points at
the tip are shared with the End patch and are not repeated.

Usage:  python3 extract_beam_field.py <tag> [<tag> ...]      (tags from cases.json)
        python3 extract_beam_field.py --all
"""
import sys as _sys, pathlib as _pl  # repository root on sys.path, for paths.py
if "paths" not in _sys.modules:
    _sys.path.insert(0, str(next(_q for _q in _pl.Path(__file__).resolve().parents if (_q / "paths.py").is_file())))
from paths import P  # noqa: E402
import json
import os
import pickle
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CFG = json.load(open(os.path.join(HERE, 'cases.json')))

# beam_field.npz is a few hundred MB per case and is pure intermediate data, so
# it is kept on LOCAL disk: the results tree normally lives on an exFAT USB
# drive that writes at ~150 kB/s.  Delete the cache to force a re-extraction.
CACHE = os.environ.get('PCA_CACHE_DIR') or os.path.join(HERE, CFG.get('beam_cache_dir', 'cache'))


def beam_field_path(tag):
    return os.path.join(CACHE, tag, 'beam_field.npz')


def interface_row_offsets(itf):
    """Map (model_part, variable) -> first row of that block in the flat data vector."""
    off, cursor = {}, 0
    for mp, var in itf.model_part_variable_pairs:
        n = itf.get_model_part(mp).size
        ncomp = 1 if var == 'pressure' else 3
        off[(mp, var)] = (cursor, n, ncomp)
        cursor += n * ncomp
    return off, cursor


def unique_xy(mp):
    """Unique (x, y) of a model part + one representative node index for each."""
    xy = np.c_[mp.x0, mp.y0]
    # np.unique sorts; we want a stable first-occurrence map instead
    seen, idx = {}, []
    for i, (x, y) in enumerate(xy):
        key = (round(float(x), 12), round(float(y), 12))
        if key not in seen:
            seen[key] = i
            idx.append(i)
    idx = np.array(idx, dtype=int)
    return xy[idx], idx


def build_ordering(itf):
    """Return (X0, node_rows) where node_rows[i] = flat row index of the x-component."""
    off, _ = interface_row_offsets(itf)
    parts = {}
    for (mp, var) in off:
        if var != 'displacement':
            continue
        m = itf.get_model_part(mp)
        xy, idx = unique_xy(m)
        base, _, ncomp = off[(mp, var)]
        parts[mp] = dict(xy=xy, rows=base + ncomp * idx)

    top = next(k for k in parts if 'Top' in k or 'top' in k)
    end = next(k for k in parts if 'End' in k or 'end' in k)
    bot = next(k for k in parts if 'Bottom' in k or 'bottom' in k)

    y_top = float(np.median(parts[top]['xy'][:, 1]))
    y_bot = float(np.median(parts[bot]['xy'][:, 1]))

    # Loop order follows the original beam_field.npz:
    # Bottom (root -> tip), End interior (bottom -> top), Top (tip -> root).
    o = np.argsort(parts[bot]['xy'][:, 0], kind='stable')
    seg = [(parts[bot]['xy'][o], parts[bot]['rows'][o])]

    # End: interior only (the two corners are already carried by Bottom/Top)
    exy, erows = parts[end]['xy'], parts[end]['rows']
    keep = ~(np.isclose(exy[:, 1], y_top) | np.isclose(exy[:, 1], y_bot))
    o = np.argsort(exy[keep][:, 1], kind='stable')
    seg.append((exy[keep][o], erows[keep][o]))

    o = np.argsort(-parts[top]['xy'][:, 0], kind='stable')
    seg.append((parts[top]['xy'][o], parts[top]['rows'][o]))

    X0 = np.vstack([s[0] for s in seg])
    rows = np.concatenate([s[1] for s in seg])
    n_bot = len(seg[0][0])          # the tip is the last point of the Bottom run
    return X0, rows, n_bot


def extract(case, root, target_dt, outdir):
    cdir = P(os.path.join(root, case['dir']))      # cases.json keeps the workstation paths
    ppath = P(os.path.join(cdir, case['pickle'])) if os.path.isabs(case['pickle']) else os.path.join(cdir, case['pickle'])
    print(f"[{case['tag']}] loading {ppath} "
          f"({os.path.getsize(ppath) / 1e9:.2f} GB) ...", flush=True)
    with open(ppath, 'rb') as f:
        res = pickle.load(f)

    itf = res['interface_x']
    X0, rows, n_bot = build_ordering(itf)
    P = X0.shape[0]

    sol = res['solution_x']                      # (ndof, K)
    dt = float(res['delta_t'])
    ts0 = int(res.get('timestep_start', 0))
    K = sol.shape[1]

    stride = max(1, int(round(target_dt / dt)))
    sel = np.arange(0, K, stride)
    t = (ts0 + sel) * dt

    Ux = np.ascontiguousarray(sol[rows, :][:, sel].T)          # (Ksub, P)
    Uy = np.ascontiguousarray(sol[rows + 1, :][:, sel].T)

    tip_idx = n_bot - 1                          # last Bottom point = flap tip
    os.makedirs(outdir, exist_ok=True)
    out = os.path.join(outdir, 'beam_field.npz')
    np.savez(
        out, X0=X0, t=t, Ux=Ux, Uy=Uy,
        case=case['dir'], tag=case['tag'], UP=case['UP'], tD=case['tD'],
        E=case['E'], dt_raw=dt, stride=stride, dt=dt * stride,
        n_bot=n_bot, tip_idx=tip_idx, pickle_file=case['pickle'])
    print(f"[{case['tag']}] P={P} (bot={n_bot})  K={K} -> {len(sel)} @ dt={dt*stride:g}s"
          f"  t=[{t[0]:.4f}, {t[-1]:.4f}]  tip_idx={tip_idx}\n"
          f"[{case['tag']}] wrote {out} ({os.path.getsize(out)/1e6:.1f} MB)", flush=True)
    del res, sol


def main(argv):
    force = '--force' in argv
    tags = [a for a in argv if not a.startswith('--')]
    if not tags:
        tags = [c['tag'] for c in CFG['cases']]
    for tag in tags:
        case = next(c for c in CFG['cases'] if c['tag'] == tag)
        outdir = os.path.dirname(beam_field_path(tag))
        if os.path.exists(beam_field_path(tag)) and not force:
            print(f"[{tag}] beam_field.npz exists, skipping (use --force to redo)")
            continue
        extract(case, CFG['root'], CFG['target_dt'], outdir)


if __name__ == '__main__':
    main(sys.argv[1:])
