"""Do isolated stationary calibrations transfer to one joined ten-holder meter?"""

from hashlib import sha256
from itertools import permutations
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import steady_pair as s

UNIT = 10**10
CASES = ("CCCLUULCCC", "LCCCULCCCU")


def half(n, start):
    words = sorted(set(permutations([1, 1, 1, 5] + [4] * (n - 4))))
    w = np.array(words)
    e = (np.cumsum(np.array(s.p.e.m.Q)[w], axis=1) ** 2).sum(1) / 108
    eye = np.eye(len(w))
    u = eye
    d = 0
    for layer in s.LAYERS:
        h = np.diag(e)
        for edge in layer:
            b = edge - start
            if 0 <= b < n - 1:
                order = np.arange(n)
                order[[b, b + 1]] = order[[b + 1, b]]
                swap = eye[[words.index(tuple(row)) for row in w[:, order]]]
                swap[(w[:, b] == 1) & (w[:, b + 1] == 1)] *= -1
                h += s.G * (eye - swap)
        d = d + u.conj().T @ h @ u
        u = expm(-1j * h) @ u
    z, v = np.linalg.eig(u)
    assert (np.abs(z[:, None] - z) + eye).min() > 0.0038
    assert np.linalg.norm(v.conj().T @ v - eye) < 1e-10
    f = (v * np.diag(v.conj().T @ d @ v).real) @ v.conj().T
    assert np.linalg.norm(f @ u - u @ f) < 1e-10
    return words, f, u


def record(x):
    return np.rint(UNIT * np.asarray(x)).astype(int).tolist()


def witness(g, cut):
    left, a, u = half(cut, 0)
    r, b, v = half(10 - cut, cut)
    words = [x + y for x in left for y in r]
    ids = {tuple(row): j for j, row in enumerate(g.data[0])}
    idx = [ids[row] for row in words]
    f = np.kron(a, np.eye(len(b))) + np.kron(np.eye(len(a)), b)
    means = {}
    for row, price in zip(words, f.diagonal().real, strict=True):
        key = "".join({1: "C", 5: "L", 4: "U"}[j] for j in row)
        if key in CASES or key[4:6] == "UU":
            means[key] = price / 32

    def embed(x):
        y = np.zeros((len(ids), 5), complex)
        y[idx] = x[:, None] * g.det
        return y.ravel()

    x = np.eye(len(words))[:, words.index((1, 1, 1, 5, 4, 4, 5, 1, 1, 1))]
    z = f @ x / 16 - x
    y, t = embed(x), embed(z)

    def ports(a, b):
        return [np.linalg.norm(a + sign * b) ** 2 / 4 for sign in (1, -1, 1j, -1j)]

    def compare(uy, ut):
        return ports(t, uy) + ports(y, ut)

    minima = record([np.linalg.eigvalsh(a)[0], np.linalg.eigvalsh(b)[0]])
    a, b = y, t
    for layer in s.LAYERS:
        gate = g.layer(layer)
        a, b = gate @ a, gate @ b
    off = np.kron(u, v)
    return dict(
        minima=minima,
        mean={k: record(v) for k, v in means.items()},
        joined=record(compare(a, b)),
        isolated=record(compare(embed(off @ x), embed(off @ z))),
    )


def read(mounted=False):
    source = Path(s.__file__).with_suffix(".json").read_bytes()
    g = s.Guide()
    return dict(
        chart=s.wiring(mounted),
        source_sha256=sha256(source).hexdigest(),
        unit=UNIT,
        divisions=[witness(g, j) for j in (4, 5, 6)],
    )


verify = s.replay("divisions")

if __name__ == "__main__":
    s.p.e.cli(read, __file__, verify=verify)
