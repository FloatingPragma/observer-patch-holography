"""A fixed division and no reset between two, three or four isolated sweeps."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.sparse.linalg import eigsh

from . import protected_split as p

FLOORS = (3.164, 3.358, 3.468)
SHIFT = 0.00001
ALLOWANCE = 0.0001


def factor(a):
    x = np.linalg.cholesky(a)
    assert np.linalg.norm(a - x @ x.conj().T, ord=np.inf) < 1e-8


def averages(d, u):
    term = d.toarray()
    total = term.copy()
    adjoint = u.conj().T
    for k in (2, 3, 4):
        # U† term U, keeping the electric wait on every idle visit.
        term = (u.T @ (adjoint @ term).T).T
        total += term
        yield total / k


def minimum(h):
    _, v = eigsh(h, k=1, which="SA", v0=np.ones(len(h)), tol=1e-9)
    x = v[:, 0]
    z = float(np.vdot(x, h @ x).real / np.vdot(x, x).real)
    factor(h - (z - SHIFT) * np.eye(len(h)))
    return z


def stationary(d, u):
    """Isolate one feasible line by a residual and a factor on the complement."""
    eye = np.eye(u.shape[0])
    z, v = np.linalg.eig(u.toarray())
    j = np.argmin(abs(z - np.exp(-1.4854j)))
    x = v[:, j] / np.linalg.norm(v[:, j])
    a = u.toarray() - z[j] * eye
    assert np.linalg.norm(a @ x) < 1e-12
    factor(a.conj().T @ a + np.outer(x, x.conj()) - 1e-6 * eye)
    assert np.linalg.norm(d.toarray(), ord=np.inf) < 100
    return float(np.vdot(x, d @ x).real)


def read(mounted=False):
    chart = p.e.m.route(12, mounted)
    source = Path(p.__file__).with_suffix(".json").read_bytes()
    ref = json.loads(source)
    assert all(ref[k] == val for k, val in chart.items())
    assert chart["layers"] == list(map(list, p.LAYERS))
    assert ref["manifest"] == p.e.m.source(mounted)[0]["manifest_sha256"]
    rows = []
    line = []
    for i in range(4, 9):
        sides = []
        for n, start in [(i, 0), (12 - i, i)]:
            _, d, u = p.half(n, start, return_sweep=True)
            sides.append([minimum(h) for h in averages(d, u)])
            if i == 6:
                line.append(stationary(d, u))
        sums = np.sum(sides, axis=0)
        assert np.all(sums - 2 * (SHIFT + ALLOWANCE) > FLOORS)
        rows.append(dict(left=i, sides=sides, sums=sums.tolist()))
    assert len(line) == 2 and sum(line) + 2 * (ALLOWANCE + 1e-5) < 3.482
    return dict(
        **chart,
        manifest=ref["manifest"],
        protected_sha256=sha256(source).hexdigest(),
        sweeps=[2, 3, 4],
        floors=list(FLOORS),
        divisions=rows,
        stationary_six=line,
    )


if __name__ == "__main__":
    p.e.cli(read, __file__)
