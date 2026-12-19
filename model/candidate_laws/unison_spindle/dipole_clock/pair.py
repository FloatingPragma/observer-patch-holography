"""Invert the exact conditional multipole means. No claims of zero-noise measurement."""

from functools import lru_cache
import json

from flint import ctx
import numpy as np
from scipy.linalg import qr

from . import flight, radius
from .read import HERE
from ..causal_clock import bounds


def means(S, U):
    """Expectations of three traceless moments from signed ledger differences."""
    M = S @ U
    q = np.einsum("ij,ik->ijk", U, U) - np.eye(3) / 3
    B = (S @ q.reshape(len(U), 9)).reshape(-1, 3, 3)
    z = M / np.linalg.norm(M, axis=1)[:, None]
    h = z @ U.T
    H = (S * ((5 * h**3 - 3 * h) / 2)).sum(axis=1)
    return M, B, H


def invert(M, B, H):
    """Only moments enter. The common gain can vary with label. Unit-template case."""
    p = np.linalg.norm(M, axis=1)
    if np.any(p <= 0):
        raise ValueError("no direction")
    z = M / p[:, None]
    v = np.einsum("tij,tj->ti", B, z) / p[:, None]
    mid = v - z * ((z * v).sum(1) / 4)[:, None]
    if np.max(abs((mid * z).sum(1))) > 1.0e-9:
        raise ValueError("not centred on the perpendicular bisector")
    length2 = H / p + 1.5 * (mid**2).sum(1)
    if np.any(length2 <= 0):
        raise ValueError("no positive distance")
    half = np.sqrt(length2)
    return np.stack((mid + half[:, None] * z, mid - half[:, None] * z), axis=1), p / (
        2 * half
    )


def exact(faces):
    """Chart dot product from the incidences alone in ball arithmetic."""
    dot = bounds.gram(bounds.adjacency(faces))

    @lru_cache(maxsize=None)
    def inner(a, b):
        return sum(dot(i, j) for i in faces[a] for j in faces[b])

    def unit(a, b):
        return inner(a, b) / (inner(a, a) * inner(b, b)).sqrt()

    return unit


def witness(t, S, X):
    # Index 0 for a double, 1 for a vacancy. All closes carry exactly one of each.
    ids = np.array([S.argmax(1), S.argmin(1)]).T
    if not np.all(abs(S).sum(1) == 2):
        raise ValueError("ambiguous identification")
    trips = []
    for color in range(2):
        for k in range(2, len(t)):
            a, b, c = ids[k - 2 : k + 1, color]
            if a == c and a != b:
                d = np.linalg.norm(X[k - 2, color] - X[k - 1, color])
                trips.append(
                    (float(d), int(a), int(b), 1 - 2 * color, int(t[k - 2] + 1))
                )
    return ids, trips


def compare(info, unit):
    m, tab, D, Q, U, *_ = flight.ledger(info)
    t, S = radius.last_pair(info, Q)
    if len(S) == 0:
        return dict(pairs=0)
    if not np.array_equal(Q[t] - Q[-1], S):
        raise ValueError("background did not cancel")
    measured = means(S, U)
    X, gain = invert(*measured)
    ids, trips = witness(t, S, X)
    # Check only after inference.
    err = float(np.max(abs(X - U[ids])))
    if err > 1.0e-10:
        raise ValueError("incorrect inversion")
    homes, first = np.unique(ids.ravel(), return_index=True)
    points = X.reshape(-1, 3)[first]
    # Anchor at the first home by ID. Select three large independent differences.
    _, _, p = qr((points - points[0]).T, pivoting=True)
    anchors = [int(homes[0])] + [int(homes[j]) for j in p[:3]]
    result = dict(
        pairs=len(t),
        distinct=len(homes),
        error=err,
        gain_error=float(abs(gain - 1).max()),
        returns=len(trips),
        centres=ids.tolist(),
        first=int(t[0] + 1),
    )
    if len(anchors) == 4:
        a, b, c, d = anchors
        i = [b, c, d]
        G = [[1 + unit(k, j) - unit(k, a) - unit(j, a) for j in i] for k in i]
        (x, y, z), (_, v, w), (_, _, q) = G
        det = x * (v * q - w * w) - y * (y * q - z * w) + z * (y * w - v * z)
        if not (x > 0 and x * v > y * y and det > 0):
            raise ArithmeticError("no positive minor")
        result.update(anchors=anchors, determinant=float(det))
    if trips:
        length, a, b, tag, when = max(trips)
        lower = int(length * 10**6) - 1
        if not (2 - 2 * unit(a, b)) * 10**12 > lower**2:
            raise ArithmeticError("unverified distance")
        result["witness"] = dict(
            home=a, via=b, tag=tag, first_close=when, microchord=lower
        )
    return result


def run():
    out = {}
    faces = None
    with ctx.workprec(128):
        for key, info, *_ in radius.receipts():
            if faces is None:
                faces = info["faces"]
                unit = exact(faces)
            if faces != info["faces"]:
                raise ValueError("different chart")
            row = out[key] = compare(info, unit)
            print(
                key,
                row.get("returns"),
                row.get("witness"),
                row.get("determinant"),
                flush=True,
            )
    return dict(manifest=radius.PIN, cases=out)


if __name__ == "__main__":
    (HERE / "pairs.json").write_text(
        json.dumps(run(), allow_nan=False, indent=1) + "\n"
    )
