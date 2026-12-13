"""Recover the parked duration prices from local charge and colour counts."""

from hashlib import sha256
from pathlib import Path

import numpy as np
from scipy.sparse import diags, eye
from scipy.sparse.linalg import expm_multiply

from . import nine_native as nn

n = nn.n
UNIT = 10**12
ANGLE = np.pi / 5


def record(x):
    return np.rint(UNIT * np.asarray(x)).astype(int).tolist()


def groups(left, a, b, identical, arms):
    # One histogram on clean input, ordinary output, phase output, biased output.
    diff = a != b
    cc = (a == 1) & (b == 1)
    bins = np.array([left, np.minimum(a, b), np.maximum(a, b)]).T
    keys, ix = np.unique(bins[diff], axis=0, return_inverse=True)
    ix = ix.ravel()
    result = []
    for i in range(2):

        def counts(rates, rev=False, i=i):
            accept = (a > b) if rev else (a < b)
            return np.bincount(
                ix, weights=(rates[:, i] * accept)[diff], minlength=len(keys)
            )

        result.append(
            dict(
                colour=record([arms[0][cc, i].sum(), arms[0][cc & identical, i].sum()]),
                rates=record(
                    np.column_stack(
                        (
                            counts(arms[0]),
                            counts(arms[0], True),
                            *(counts(row) for row in arms[1:]),
                        )
                    )
                ),
            )
        )
    return dict(keys=keys.tolist(), columns=result)


def read(mounted=False):
    chart = n.s.wiring(mounted)
    s, order, q, fields, x = nn.full(chart)
    x = x[:, :2].copy()
    path = chart["holders"]
    labels = np.asarray(s.words)[:, [s.owners.index(i) for i in path]]
    identity = eye(len(x), format="csr")
    shifted = diags((((fields - 1) ** 2 - fields**2).sum(1)) / 108, format="csr")
    entries = []
    for layer in s.layers:
        links = [k for k in layer if order[k] != 8]
        h = diags(s.electric, format="csr")
        for k in links:
            h = h + nn.dynamics.RATE * (identity - identity[s.swaps[k]])
        pulse = np.exp(1j * ANGLE * q[:, order[links]].sum(1))
        out = expm_multiply(-1j * h, np.column_stack((x, pulse[:, None] * x)))
        biased = expm_multiply(-1j * (h + shifted), x)
        arms = [abs(y) ** 2 for y in (x, out[:, :2], out[:, 2:], biased)]
        bonds = {}
        for k in order[links]:
            left = fields[:, k - 1] if k else np.zeros(len(x), dtype=int)
            bonds[str(k)] = groups(
                left, q[:, k], q[:, k + 1], labels[:, k] == labels[:, k + 1], arms
            )
        entries.append(dict(square=record(arms[0].T @ (fields**2)), bonds=bonds))
        x = out[:, :2].copy()
    return dict(
        manifest=chart["manifest"],
        native_sha256=sha256(
            Path(nn.__file__).with_suffix(".json").read_bytes()
        ).hexdigest(),
        unit=UNIT,
        stops=entries,
    )


def weights(key, method):
    """Weights for the odd contribution of a single unresolved pair block."""
    left, a, b = key
    g = nn.dynamics.RATE
    matrix = []
    rhs = []
    assert method in ("pulse", "field")
    for test in (False, True):
        f = left - int(test and method == "field")
        d = ((f + a) ** 2 - (f + b) ** 2) / 216
        w = np.hypot(g, d)
        t = np.sin(w) / w
        hop = g * g * t * t
        phase = (b - a) * ANGLE if test and method == "pulse" else 0
        coeff = (-d * t + 1j * np.cos(w)) * g * t * np.exp(1j * phase)
        matrix.append([2 * coeff.real, -2 * coeff.imag])
        rhs.append([hop - 1, -hop, int(not test), int(test)])
    return np.array([0.5, 0.5, 0, 0]) - np.linalg.solve(matrix, rhs)[0]


def recover(row, method):
    w = np.array([weights(key, method) for key in row["keys"]])
    estimates = []
    for col in row["columns"]:
        p, q = col["colour"]
        histogram = np.array(col["rates"])[:, [0, 1, 2, 3 if method == "pulse" else 4]]
        estimates.append((p - 2 * q + np.sum(w * histogram)) / UNIT)
    return np.asarray(estimates), np.sum(abs(w)) + 3


verify = n.s.replay("stops")

if __name__ == "__main__":
    n.s.p.e.cli(read, __file__, verify=verify)
