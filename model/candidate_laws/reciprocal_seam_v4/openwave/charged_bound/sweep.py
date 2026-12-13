"""Compactness through twelve ordered sweeps from a single mean launch price."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from mpmath import iv
from scipy.linalg import cholesky
from scipy.sparse import coo_matrix, diags, eye, kron
from scipy.sparse.linalg import eigsh

from . import bound as b
from . import joint
from ..charged_guide.charged import BASIS, contact

# (price floor proposed before subtracting the columns, number of columns)
SETTINGS = {"symmetric": (0.259, 20), "mixed": (0.2535, 19), "alternating": (0.20, 0)}
LAUNCH_PRICE = 0.17805
PENALTIES = (0.02, 0.04, 0.08, 0.16, 0.32, 0.55, 1.0)
WIDTHS = (7, 10, 13)


def hamiltonian(launch, kind, period=7, exits=True):
    """The compression pays for both possible moves out of the launch."""
    hop = b.RATE / period
    diag = launch.cost / b.DEN
    if exits:
        diag[launch.x[0] == launch.lo, :] += hop
        diag[launch.x[-1] == launch.hi, :] += hop
    moves = []
    for r, (i, j) in enumerate(launch.slots):
        moves.extend(
            zip((4 * i[:, None] + b.R).ravel(), (4 * j[:, None] + b.R).ravel())
        )
        if r < 3:
            k = np.flatnonzero(launch.x[r] + 1 == launch.x[r + 1])
            moves.extend(zip(4 * k + r, 4 * k + r + 1))
    i, j = map(np.array, zip(*moves))
    h = coo_matrix(
        (np.full(i.size, -hop), (i, j)), shape=(diag.size, diag.size)
    ).tocsr()
    h = h + h.T
    h.setdiag(diag.ravel() - np.asarray(h.sum(axis=1)).ravel())
    if kind == "symmetric":
        return h
    if kind == "mixed":
        h = kron(h, eye(2), format="csr")
    for r in range(3):
        for u in set(b.R) - {r, r + 1}:
            w = np.zeros(launch.cost.shape)
            w[launch.x[r] + 1 == launch.x[r + 1], u] = hop
            if kind == "mixed":
                i = r - int(u < r)
                x = BASIS[i] - BASIS[i + 1]
                h += kron(diags(w.ravel()), np.outer(x, x), format="csr")
            else:
                assert kind == "alternating"
                h += diags(2 * w.ravel())
    return h


def gates():
    """Enclose scalar inputs independently of SciPy's matrix exponential."""
    precision = iv.dps
    try:
        iv.dps = 35
        g = iv.pi / 4

        def bound(a, z):
            assert abs(a - iv.mpc(float(z.real), float(z.imag))) < 1e-14

        assert b.DEN == 108
        bound(g, b.RATE)
        norms = [iv.sqrt(2), iv.sqrt(6)]
        basis = [[1, 1], [-1, 1], [0, -2]]
        for i, row in enumerate(basis):
            for j, v in enumerate(row):
                bound(v / norms[j], BASIS[i, j])
        for j in (0, 1):
            diff = [(basis[j][i] - basis[j + 1][i]) / v for i, v in enumerate(norms)]
            for (u, v), c in np.ndenumerate(contact(j)):
                bound(int(u == v) - (1 + iv.j) * diff[u] * diff[v] / 2, c)
        for d in range(-9, 10):
            z = iv.mpf(d) / 216
            omega = iv.sqrt(g * g + z * z)
            for (u, v), c in np.ndenumerate(b.turn(d / 108)):
                h = (-1, 1)[u] * z if u == v else -g
                factor = iv.exp(iv.j * ((2 * u - 1) * z - g))
                bound(
                    factor
                    * (int(u == v) * iv.cos(omega) - iv.j * h * iv.sin(omega) / omega),
                    c,
                )
        price = np.exp((-1j / b.DEN) * np.arange(532))
        for n, u in enumerate(price):
            bound(iv.exp(-iv.j * n / 108), u)
    finally:
        iv.dps = precision


def positive(mat):
    """Check the returned factor against every row, independent of the eigensolver."""
    rows = len(mat)
    lower = cholesky(mat, lower=True, check_finite=True)
    assert rows <= 5720 and np.max(abs(mat)) < 4
    assert (abs(lower) ** 2).sum(axis=1).max() < 4
    for i in range(0, rows, 256):
        block = slice(i, i + 256)
        diff = mat[block] - lower[block] @ lower.conj().T
        assert np.max(abs(diff).sum(axis=1)) < 1e-8


def low(launch, kind):
    h = hamiltonian(launch, kind)
    cutoff, n = SETTINGS[kind]
    if n:
        val, v = eigsh(h, k=n, which="SA", tol=1e-12, v0=np.linspace(1, 2, h.shape[0]))
        w = v * np.sqrt(cutoff + 0.0001 - val)
        assert np.max(abs(w.T @ w).sum(axis=1)) < 0.2
    else:
        w = np.empty((h.shape[0], 0))
    mat = h.toarray()
    mat += w @ w.T
    mat[np.diag_indices(len(mat))] -= cutoff + 0.00002
    positive(mat)
    return w


def advance(w, space, plan, phase, kind, lo, hi):
    joint.apply(w, space, plan, phase, -1 if kind == "alternating" else 1, lo, hi)
    if kind != "mixed":
        return
    # For two occupied positive ranks use their two-dimensional transposition.
    for i, j, u in plan:
        if np.ndim(j):
            continue
        k = i[(space.x[0, i] >= lo) & (space.x[-1, i] <= hi)]
        if not len(k):
            continue
        for label in set(b.R) - {j, j + 1}:
            gate = contact(j - int(label < j))
            w[k, label] = (gate @ w[k, label].reshape((len(k), 2, -1))).reshape(
                len(k), -1
            )


def candidate(q, gram, cutoff, penalty):
    # Locate a trial lower bound by bisection. Only the verified last step matters.
    left, right = 0.12, min(0.20, cutoff)
    for _ in range(18):
        e = (left + right) / 2
        d = cutoff - e
        f = 1 if penalty is None else penalty / (penalty + d)
        if np.linalg.eigvalsh(gram - f * q)[-1] < d:
            left = e
        else:
            right = e
    # Round down to a 0.0001 grid with one extra step of slack.
    e = (int(left * 10000) - 1) / 10000
    d = cutoff - e
    f = 1 if penalty is None else penalty / (penalty + d)
    positive((d - 0.00001) * np.eye(len(gram)) - gram + f * q)
    return e


def certify(launch, kind, layers):
    w = low(launch, kind)
    cutoff, n = SETTINGS[kind]
    if not n:
        return
    space = b.Space(*b.cone(launch.lo, launch.hi, layers * 12))
    assert (space.lo, space.hi) == (997, 1056)
    plans = b.layers_for(space, layers)
    phase = np.exp((-1j / b.DEN) * space.cost)
    gram = w.T @ w
    x = np.zeros((space.size, 4, n * (1 + (kind == "mixed"))), complex)
    x[b.indices(launch.x - space.lo)] = w.reshape((launch.size, 4, -1))
    diameter = space.x[-1] - space.x[0]
    lo, hi = launch.lo, launch.hi
    result = {str(a): [] for a in WIDTHS}
    for t in range(85):
        if t:
            m = (t - 1) % 7
            lo, hi = b.cone(lo, hi, [layers[m]])
            advance(x, space, plans[m], phase, kind, lo, hi)
        for width in WIDTHS:
            z = x[diameter < width].reshape((-1, n))
            assert len(z) < 150000
            q = z.conj().T @ z
            result[str(width)].append(
                [candidate(q, gram, cutoff, a) for a in (None, *PENALTIES)]
            )
    return result


def run():
    gates()
    data, _, layers, _ = b.setup()
    raw = Path(__file__).with_name("split.json").read_bytes()
    split = json.loads(raw)
    assert split["manifest_sha256"] == data["manifest_sha256"]
    assert split["guide_sha256"] == b.GUIDE_SHA and len(layers) == 7
    assert split["symmetric"][0]["price"] < LAUNCH_PRICE
    launch = b.Space(1019, 1031)
    out = {k: certify(launch, k, layers) for k in SETTINGS}
    rows = {}
    for width in WIDTHS:
        key = str(width)
        a = np.asarray(out["symmetric"][key])
        z = np.asarray(out["mixed"][key])
        by_stop = np.minimum(a, z)
        floors = by_stop.min(axis=0)
        pos = (floors[1:] - LAUNCH_PRICE) / PENALTIES
        i = int(np.argmax(pos))
        rows[key] = dict(
            floors=floors.tolist(),
            first_worst_count=by_stop.argmin(axis=0).tolist(),
            symmetric=a.min(axis=0).tolist(),
            mixed=z.min(axis=0).tolist(),
            complete_separation=float(floors[0]),
            penalty=PENALTIES[i],
            implied=float(pos[i]),
            stops=[
                dict(count=t, separated=float(u[0]), price_plus_penalty=float(u[i + 1]))
                for t, u in enumerate(by_stop)
                if t % 7 == 0
            ],
        )
    return dict(
        manifest_sha256=data["manifest_sha256"],
        guide_sha256=b.GUIDE_SHA,
        source=sha256(raw).hexdigest(),
        launch=[1019, 1031],
        period=7,
        counts=85,
        threshold=LAUNCH_PRICE,
        settings={k: list(v) for k, v in SETTINGS.items()},
        penalties=[None, *PENALTIES],
        rows=rows,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("checks required")
    result = run()
    path = Path(__file__).with_suffix(".json")
    if args.write:
        path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    b.check(result, json.loads(path.read_bytes()))
    print("Verified", path)
