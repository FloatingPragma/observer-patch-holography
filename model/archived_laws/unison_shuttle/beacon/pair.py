"""Read a transported sign and an orthogonal circulation from the same openings."""

from hashlib import sha256
import json
from pathlib import Path
from statistics import NormalDist
import sys

import numpy as np

from ..cycles import paths
from ..transit import carriers, surveys
from . import balance

HERE = balance.HERE
Z, WIDE = (NormalDist().inv_cdf(1 - 0.01 / (2 * n)) for n in (32, 60))


def measure(w, y):
    if w.shape != y.shape or np.any(w.sum(0)) or w.dtype != np.int64:
        raise ValueError("misaligned or uncentred opening weights")
    if w.size * int(np.max(abs(w))) ** 2 >= 2**63:
        raise ValueError("sum of squares might overflow")
    squares = int(np.sum(w * w))
    out = dict(squares=squares, digest=sha256(w.astype("<i8").tobytes()).hexdigest())
    if not squares:
        return out
    se = (3 * squares) ** 0.5
    contrast = float(np.sum(w * y))
    z = contrast / se
    return dict(
        **out,
        contrast=contrast,
        se=se,
        z=z,
        floor=3 * max(0, z - Z) ** 2,
        wider_floor=3 * max(0, z - WIDE) ** 2,
    )


def difference(A, D, u):
    # Map loop readings to the next opening minus this opening.
    weights = (A @ u.T).T
    w = -np.diff(weights, axis=0, prepend=0, append=0)
    if np.any(D @ w.T):
        raise ValueError("not closed")
    return w


def score(A, D, homes, sign, q, y, gain, rate):
    n = len(homes)
    assert n == len(q) == len(y) == len(gain) + 1 == len(rate) + 1
    assert sign in (-1, 1) and np.all(q[np.arange(n), homes] == sign)
    h = np.zeros_like(q, dtype=np.int64)
    h[np.arange(n), homes] = sign
    h = h * n - h.sum(axis=0)
    path = (D.T @ h.T).T
    out = dict(path=measure(path, y))
    out["path"]["prediction"] = int(np.sum(q * h))
    # An incident home moving charge on its third side also excludes the ring.
    touched = abs(D) @ (gain.T != 0).astype(np.int64)
    incident = abs(D) @ abs(A)
    quiet = (incident.T @ touched).T == 0
    near = np.asarray(incident[np.unique(homes)].sum(0)).ravel() > 0
    size = np.asarray(abs(A).sum(axis=0)).ravel()
    z = (2 * rate[:, :, 1] - 3 * rate[:, :, 3]) / 5
    if not np.all(np.isfinite(z)) or np.max(abs(z)) >= 1024:
        raise ValueError("out of range")
    u = np.rint(-2048 * z / size).astype(np.int64)
    for name, mask in (("quiet", quiet), ("near", quiet & near)):
        w = difference(A, D, u * mask)
        if np.sum(w * path) != 0:
            raise ValueError("nonorthogonal directions")
        out[name] = dict(**measure(w, y), rings=int(np.count_nonzero(mask)))
    return out


def history(root, data, old):
    info, tape, digest = surveys.open_survey(root, 0)
    assert digest == data["manifest"]
    end = data["end"]
    tags, q, pair = carriers.complete_tracks(info, tape, end)
    mesh, _, _, u, _, x = paths.arrangements(info, tape["lab"])
    assert np.array_equal(mesh.pair, pair)
    A, D = balance.matrices(mesh)
    out = []
    for trip, trail in zip(data["passages"], old, strict=True):
        start, n, stop, m, sign = trip[:5]
        homes = np.array(trail["homes"])
        assert len(homes) == m - n + 1 and homes[0] == start and homes[-1] == stop
        tag = tags[n - 1, start]
        assert tag >= 0 and np.all(tags[np.arange(n - 1, m), homes] == tag)
        targets = slice(n, m + 1)
        # Target 0 is the opening immediately after the departure close.
        y = (tape["lo"][targets] + tape["hi"][targets]) / 2
        result = score(
            A, D, homes, sign, q[n - 1 : m], y, x[n:m] - u[n:m], tape["rate"][n:m]
        )
        out.append(dict(trip=trip[:5], manifest=digest, **result))
    return out


def run(*roots):
    carrier = (surveys.HERE / "carriers.json").read_bytes()
    trail = (surveys.HERE / "trail.json").read_bytes()
    previous = json.loads(trail)
    assert previous["carriers"] == sha256(carrier).hexdigest()
    d = {}
    for root, (key, data) in zip(
        roots, json.loads(carrier)["histories"].items(), strict=True
    ):
        d[key] = history(root, data, previous["histories"][key])
    assert sum(map(len, d.values())) == 8
    return dict(
        plan=sha256((HERE / "PAIR_PLAN.md").read_bytes()).hexdigest(),
        trail=sha256(trail).hexdigest(),
        critical=Z,
        wider=WIDE,
        histories=d,
    )


if __name__ == "__main__":
    print(json.dumps(run(*map(Path, sys.argv[1:])), indent=1, allow_nan=False))
