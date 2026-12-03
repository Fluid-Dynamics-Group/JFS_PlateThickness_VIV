"""Minimal OpenFOAM reader: polyMesh (points/faces/owner/boundary) + volScalarField.

Handles both ASCII and binary (label=32, scalar=64) formats, and gzipped files.
"""
import gzip
import os
import re

import numpy as np


def _read_bytes(path):
    for cand in (path, path + ".gz"):
        if os.path.exists(cand):
            if cand.endswith(".gz"):
                with gzip.open(cand, "rb") as fh:
                    return fh.read()
            with open(cand, "rb") as fh:
                return fh.read()
    raise FileNotFoundError(path)


def _header(buf):
    """Return (format, class, position just after the FoamFile block)."""
    i = buf.index(b"FoamFile")
    j = buf.index(b"{", i)
    k = buf.index(b"}", j)
    head = buf[j:k].decode("latin-1")
    fmt = re.search(r"format\s+(\w+)", head).group(1)
    cls = re.search(r"class\s+(\w+)", head).group(1)
    return fmt, cls, k + 1


_NUM_OPEN = re.compile(rb"(\d+)\s*\(")


def _find_list(buf, pos):
    """Locate the next `<count>(` list opener at/after pos, skipping comments."""
    while True:
        m = _NUM_OPEN.search(buf, pos)
        if m is None:
            return None
        # reject matches inside the banner comment lines
        line_start = buf.rfind(b"\n", 0, m.start()) + 1
        line = buf[line_start:m.start()]
        if b"//" in line or b"*" in line:
            pos = m.end()
            continue
        return m


def _ascii_slice(buf, start):
    """Return the bytes between the opening `(` at start-1 and its matching `)`."""
    depth = 1
    i = start
    n = len(buf)
    while i < n:
        c = buf[i]
        if c == 0x28:  # (
            depth += 1
        elif c == 0x29:  # )
            depth -= 1
            if depth == 0:
                return buf[start:i], i + 1
        i += 1
    raise ValueError("unbalanced parentheses")


def _read_scalar_list(buf, pos, fmt):
    m = _find_list(buf, pos)
    n = int(m.group(1))
    start = m.end()
    if fmt == "binary":
        data = np.frombuffer(buf, dtype="<f8", count=n, offset=start)
        return data, start + 8 * n + 1
    body, nxt = _ascii_slice(buf, start)
    return np.array(body.split(), dtype=np.float64), nxt


def _read_label_list(buf, pos, fmt):
    m = _find_list(buf, pos)
    n = int(m.group(1))
    start = m.end()
    if fmt == "binary":
        data = np.frombuffer(buf, dtype="<i4", count=n, offset=start)
        return data, start + 4 * n + 1
    body, nxt = _ascii_slice(buf, start)
    return np.array(body.split(), dtype=np.int64), nxt


def read_points(case):
    buf = _read_bytes(os.path.join(case, "constant", "polyMesh", "points"))
    fmt, cls, pos = _header(buf)
    m = _find_list(buf, pos)
    n = int(m.group(1))
    start = m.end()
    if fmt == "binary":
        return np.frombuffer(buf, dtype="<f8", count=3 * n, offset=start).reshape(n, 3)
    body, _ = _ascii_slice(buf, start)
    vals = np.array(body.replace(b"(", b" ").replace(b")", b" ").split(), dtype=np.float64)
    return vals.reshape(n, 3)


def read_faces(case):
    """Return (offsets, verts) in compact CSR form."""
    buf = _read_bytes(os.path.join(case, "constant", "polyMesh", "faces"))
    fmt, cls, pos = _header(buf)
    if cls == "faceCompactList":
        offs, pos = _read_label_list(buf, pos, fmt)
        verts, _ = _read_label_list(buf, pos, fmt)
        return offs.astype(np.int64), verts.astype(np.int64)
    # faceList
    m = _find_list(buf, pos)
    n = int(m.group(1))
    start = m.end()
    if fmt == "binary":
        raise NotImplementedError("binary faceList")
    body, _ = _ascii_slice(buf, start)
    faces = re.findall(rb"(\d+)\s*\(([^)]*)\)", body)
    offs = np.zeros(n + 1, dtype=np.int64)
    chunks = []
    for i, (cnt, vs) in enumerate(faces):
        arr = np.array(vs.split(), dtype=np.int64)
        chunks.append(arr)
        offs[i + 1] = offs[i] + len(arr)
    return offs, np.concatenate(chunks)


def read_owner(case):
    buf = _read_bytes(os.path.join(case, "constant", "polyMesh", "owner"))
    fmt, cls, pos = _header(buf)
    owner, _ = _read_label_list(buf, pos, fmt)
    return owner.astype(np.int64)


def read_boundary(case):
    """Return {name: (nFaces, startFace, type)} preserving file order."""
    buf = _read_bytes(os.path.join(case, "constant", "polyMesh", "boundary"))
    _, _, pos = _header(buf)
    txt = buf[pos:].decode("latin-1")
    out = {}
    for m in re.finditer(r"(\w+)\s*\{(.*?)\}", txt, re.S):
        name, body = m.group(1), m.group(2)
        nf = re.search(r"nFaces\s+(\d+)", body)
        sf = re.search(r"startFace\s+(\d+)", body)
        ty = re.search(r"type\s+(\w+)", body)
        if nf and sf:
            out[name] = (int(nf.group(1)), int(sf.group(1)), ty.group(1) if ty else "")
    return out


def read_volscalar_internal(case, time):
    """Return the internalField of a volScalarField as an array (cell values)."""
    path = os.path.join(case, str(time), "p")
    buf = _read_bytes(path)
    fmt, cls, pos = _header(buf)
    i = buf.index(b"internalField", pos)
    seg = buf[i:i + 200]
    first = seg.split(b"\n")[0]
    # NB "nonuniform" contains "uniform", so it must be excluded explicitly
    if b"uniform" in first and b"nonuniform" not in first:
        val = float(re.search(rb"uniform\s+([-\deE.+]+)", seg).group(1))
        return np.array([val])
    data, _ = _read_scalar_list(buf, i, fmt)
    return data


def read_volvector_internal(case, time, field="U"):
    """Return the internalField of a volVectorField as an (ncell, 3) array."""
    path = os.path.join(case, str(time), field)
    buf = _read_bytes(path)
    fmt, cls, pos = _header(buf)
    i = buf.index(b"internalField", pos)
    seg = buf[i:i + 200]
    first = seg.split(b"\n")[0]
    if b"uniform" in first and b"nonuniform" not in first:
        v = re.search(rb"uniform\s*\(([^)]*)\)", seg).group(1)
        return np.array(v.split(), dtype=np.float64).reshape(1, 3)
    m = _find_list(buf, i)
    n = int(m.group(1))
    start = m.end()
    if fmt == "binary":
        return np.frombuffer(buf, dtype="<f8", count=3 * n, offset=start).reshape(n, 3)
    body, _ = _ascii_slice(buf, start)
    vals = np.array(body.replace(b"(", b" ").replace(b")", b" ").split(), dtype=np.float64)
    return vals.reshape(n, 3)


def read_patch_field(case, time, field, patch):
    """Return explicit boundary values for `patch` if written, else None."""
    buf = _read_bytes(os.path.join(case, str(time), field))
    fmt, _, pos = _header(buf)
    i = buf.index(b"boundaryField", pos)
    txt = buf[i:].decode("latin-1", errors="replace")
    m = re.search(r"\b" + patch + r"\s*\{(.*?)\n    \}", txt, re.S)
    if not m:
        return None
    body = m.group(1)
    if "uniform" in body and "value" in body:
        v = re.search(r"value\s+uniform\s+([-\deE.+]+)", body)
        if v:
            return float(v.group(1))
    return None


def face_centres(points, offs, verts, fids):
    """Area-weighted centroids for the given face ids."""
    out = np.empty((len(fids), 3))
    for k, f in enumerate(fids):
        pts = points[verts[offs[f]:offs[f + 1]]]
        c = pts.mean(axis=0)
        # triangle-fan decomposition (matches OpenFOAM for n>3)
        if len(pts) > 3:
            a = pts
            b = np.roll(pts, -1, axis=0)
            tc = (a + b + c) / 3.0
            ta = 0.5 * np.linalg.norm(np.cross(b - a, c - a), axis=1)
            s = ta.sum()
            c = (tc * ta[:, None]).sum(axis=0) / s if s > 0 else c
        out[k] = c
    return out


def face_normals_areas(points, offs, verts, fids):
    nrm = np.empty((len(fids), 3))
    area = np.empty(len(fids))
    for k, f in enumerate(fids):
        pts = points[verts[offs[f]:offs[f + 1]]]
        c = pts.mean(axis=0)
        a = pts
        b = np.roll(pts, -1, axis=0)
        n = 0.5 * np.cross(b - a, c - a)
        nv = n.sum(axis=0)
        mag = np.linalg.norm(nv)
        area[k] = mag
        nrm[k] = nv / mag if mag > 0 else nv
    return nrm, area
