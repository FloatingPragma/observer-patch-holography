"""Read the second channel from the oriented triangle determinant, with no energy input."""

import json
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix
from .. import spectral
from ...chime import conditioning, memory

HERE = Path(__file__).parent
H = spectral.H
CELL = np.sqrt(3) / (3 * H * H)


def pairing(f, faces):
    """Antisymmetric bilinear form equal to twice the integrated exterior product."""
    weight = np.repeat(np.mean(f[faces], axis=1), 3)
    a = faces.ravel()
    b = np.roll(faces, -1, axis=1).ravel()
    mat = coo_matrix((weight, (a, b)), shape=(len(f), len(f))).tocsr()
    return mat - mat.T


def panels(log, number=3):
    faces = np.array(log["faces"])
    area = memory.chart(log)[1]
    k, V, _ = conditioning.modes(log)
    F = V / np.sqrt(area[:, None])
    keys = k.round(8)
    for tag in np.unique(keys)[:number]:
        subset = keys == tag
        a = np.zeros((len(k), len(k)))
        b = np.zeros_like(a)
        p2 = H**2 * np.mean(k[subset])
        for f in F[:, subset].T:
            mat = pairing(f, faces)
            C = F.T @ (mat @ F)
            G = F.T @ ((area * f)[:, None] * F)
            if abs(C + C.T).max() > 1e-9 or abs(G - G.T).max() > 1e-9:
                raise ValueError("parity")
            a += G * G
            b += C * C
        yield k, p2, a / np.sum(subset), 2 * b / (np.sum(subset) * CELL**2 * p2)


def bilinear(X, M):
    n = len(X)
    sumx = np.sum(X, axis=0)
    return (sumx @ M @ sumx - np.sum((X @ M) * X)) / (n * (n - 1))


def compare(Q, starts, k, p2, A, B):
    theta = 2 * np.arcsin(H * np.sqrt(k) / 2)
    w = np.sqrt(k * (1 - H * H * k / 4))
    q2 = (theta[:, None] + theta[None, :]) ** 2 - p2
    coeff = (1 + Q) * (np.sqrt(3) * H / (4 * w))
    alpha = (starts // 8 - 4) % 3 == 0
    out = []
    for s in spectral.SCALES:
        W = coeff * np.exp(-s * theta)
        x = W[alpha]
        y = W[~alpha]
        pred = 4 * bilinear(x, A * q2)
        measured = 4 * bilinear(y, B)
        # Projector onto spatially longitudinal current, for comparison.
        long_sq = (k[:, None] - k[None, :]) ** 2 * H**4 / p2
        control = 8 * bilinear(y, A * long_sq)
        out.append(
            dict(
                s=float(s),
                pred=float(pred),
                beta=float(measured),
                ratio=float(measured / pred),
                longitudinal=float(control / pred),
            )
        )
    return out


def run():
    from .. import observer

    log = observer.receive(3)[0]
    _, index, sizes, _, _, plan, starts, Q, finite = spectral.collect()
    # Only an eigenspace, not a choice of member within it, has invariant meaning.
    amp = np.repeat(np.add.reduceat(Q, index, axis=1) / sizes, sizes, axis=1)
    rows = []
    for k, p2, A, B in panels(log):
        item = dict(p2=float(p2))
        for name, X in [("read", amp), ("mixed", finite), ("quiet", np.ones_like(Q))]:
            item[name] = compare(X, starts, k, p2, A, B)
        rows.append(item)
    return dict(inputs=plan, rows=rows)


if __name__ == "__main__":
    r = run()
    (HERE / "current.json").write_text(json.dumps(r, indent=2, allow_nan=False) + "\n")
    for p in r["rows"]:
        print(p["p2"])
        for key in ("read", "mixed", "quiet"):
            print(key, np.round([v["ratio"] for v in p[key]], 3))
