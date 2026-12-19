"""Filter first signs using no measurements beyond the delivered contacts."""

from pathlib import Path
import json
import numpy as np
from ...chime import sphere
from ...unison_loom.connection import Mesh
from ..compass import archive

HERE = Path(__file__).parent
digest = archive.digest


def compare(info, lab):
    mesh = Mesh(info)
    u, v = mesh.ends.T
    n = len(info["faces"])
    words = sphere._codes(info).reshape(n, -1, 3).astype(int).transpose(1, 0, 2)
    if words.shape != lab.shape:
        raise ValueError("different word list")
    k = words[0, u, (lab[0, u] == v[:, None]).argmax(1)]
    second = words[0, v, (lab[0, v] == u[:, None]).argmax(1)]
    np.testing.assert_array_equal(k // 27, second // 9 % 3)
    even = (k // 27 + second // 27) % 2 == 0
    starts = words[:, :, 0] // 27
    np.testing.assert_array_equal(starts[1:], words[:-1, :, -1] // 3 % 3)
    unequal = starts[:, u] != starts[:, v]

    # Corners are common to both adjacent triangular homes.
    faces = np.asarray(info["faces"])
    corners = np.array([sorted(set(faces[a]) & set(faces[b])) for a, b in mesh.ends])
    if corners.shape != (len(k), 2):
        raise ValueError("bad adjacency")
    safe = [even]
    for r, bad in enumerate(unequal[1:], 1):
        if not safe[-1].any():
            safe.extend([safe[-1]] * (len(unequal) - r))
            break
        other = bad.copy()
        for _ in range(r):
            touched = np.zeros(mesh.size, dtype=bool)
            touched[corners[bad]] = True
            bad = touched[corners].any(axis=1)
            remember = other.copy()
            for _, ids, _ in mesh.rings:
                other[ids[remember[ids].any(axis=1)]] = True
            np.testing.assert_array_equal(bad, other)
        safe.append(safe[-1] & ~bad)
    return np.stack(safe), corners


def report():
    rows = {}
    masks = {}
    for key in archive.cases():
        info, tape = archive.inputs(key)
        safe, _ = compare(info, tape["lab"])
        masks[key] = safe
        rows[key] = safe.sum(axis=1).tolist()
    chosen = None
    for horizon in (11, 7, 3, 2):
        for key, safe in masks.items():
            if safe[horizon - 1].any():
                chosen = dict(
                    key=key,
                    horizon=horizon,
                    even=int(safe[horizon - 1].argmax()),
                    odd=int((~safe[0]).argmax()),
                )
                break
        if chosen:
            break
    return dict(
        plan=digest(HERE / "PLAN.md"),
        manifest=digest(archive.ROOT / "manifest.json"),
        counts=rows,
        choice=chosen,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
