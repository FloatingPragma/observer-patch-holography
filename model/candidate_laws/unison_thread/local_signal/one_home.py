"""Extract only observer zero's words, incident openings and local loop detector."""

from pathlib import Path
from functools import lru_cache
import json
import sys
import numpy as np
from . import settle as s

ROOT = s.HERE / "one_view"
PINS = {
    "L3-1503001": s.HERE.parent / "phase",
    "L3-1513001": s.HERE.parent / "confirm_view",
    "L3-1663001": s.HERE.parent / "clock_past" / "fresh" / "view",
}


@lru_cache(None)
def chart():
    """Home zero is the lower endpoint of all its seams."""
    sphere = s.reader.sphere
    faces = sphere.sphere(3).tolist()
    mesh = s.reader.layout(
        dict(
            faces=faces, level=3, partners=[sorted(a) for a in sphere.adjacency(faces)]
        )
    )
    edges = np.flatnonzero(mesh.pair[:, 0] == 0)
    corners = faces[0]
    mat = np.zeros((3, 3))
    for corner, ids, negative in mesh.rings:
        for v, idx, rev in zip(corner, ids, negative, strict=True):
            if v in corners:
                for j, edge in enumerate(edges):
                    loc = np.flatnonzero(idx == edge)
                    if len(loc):
                        mat[j, corners.index(v)] = (2 if rev[loc[0]] else -2) / len(idx)
    np.testing.assert_allclose(mat.sum(0), 0, atol=1e-15)
    if np.linalg.matrix_rank(mat) != 2:
        raise ValueError("bad orientation")
    return edges, corners, mesh.pair[edges, 1], mat


def export(root, key, view):
    case = json.loads((PINS[key] / "manifest.json").read_bytes())["cases"][key]
    source = root / key
    if case["files"] != {f: s.digest(source / f) for f in s.run.booking.FILES}:
        raise ValueError("different source")
    log = json.loads((source / "home.json").read_bytes())
    with np.load(source / "pass.npz") as a, np.load(source / "versions.npz") as b:
        sample = log, dict(a), dict(b)
    if s.run.check_copies(*sample) != case["seals"]:
        raise ValueError("delivery")
    head, tape, _, seal = s.law.deliver(*sample, 0)
    if seal != case["seals"][0] or "seed" in head:
        raise ValueError("wrong packet")
    edges, corners, _, _ = chart()
    n = head["passes"]
    word = s.reader.sphere._codes(head).reshape(1280, n, 3)[0]
    out = view / (key + ".npz")
    np.savez_compressed(
        out,
        word=word,
        lab=tape["lab"][:, 0],
        rate=tape["rate"][:, corners],
        lo=tape["lo"][:, edges],
        hi=tape["hi"][:, edges],
    )
    print(key, n, flush=True)
    return dict(source=s.digest(PINS[key] / "manifest.json"), file=s.digest(out))


def run(confirm, clock, view=ROOT):
    view.mkdir(exist_ok=False)
    rows = {
        k: export(root, k, view)
        for k, root in zip(PINS, (s.HERE.parent / "phase", confirm, clock), strict=True)
    }
    (view / "manifest.json").write_text(
        json.dumps(dict(plan=s.digest(s.HERE / "LOCAL_PLAN.md"), cases=rows), indent=1)
        + "\n"
    )


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
