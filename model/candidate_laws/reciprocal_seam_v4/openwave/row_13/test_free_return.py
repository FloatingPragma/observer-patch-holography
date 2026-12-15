"""All-age sharp gaps and long arbitrary-gap windows with live switches."""

from fractions import Fraction as R
from hashlib import sha256
import json

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from . import free_return as f

DATA = json.loads(f.OUT.read_bytes())


def test_fringes_and_caps():
    for path in [f.n.f.OUT, f.n.pair.N_PHASE, f.n.pair.P_PHASE]:
        assert DATA["inputs"][path.name] == sha256(path.read_bytes()).hexdigest()
    # One vacancy facing an occupied label. The same transfer floor
    # applies on every branch of both inventories, including P's boundary.
    w2 = R(11, 14) ** 2 + R(1, 36)
    assert (R(157, 200) * (1 - w2 / 6)) ** 2 > R(24, 49)
    b = R(25, 49)
    for side, c, cap in [("N", R(".65"), R(".993")), ("P", R(".63"), R(".995"))]:
        a, d, x, y = [2 * R(v, DATA["unit"]) - 1 for v in DATA["hits"][side]]
        bound = c + 8 * R(".0001")
        assert min(a, d) > bound
        mu = (a + d) / 2
        assert (a - bound) * (d - bound) > (x - mu) ** 2 + (y - mu) ** 2
        assert 1 > c > b
        residual = 2 * (cap - R(".0001")) - 1 - b * c
        assert residual > 0 and residual**2 > (1 - b * b) * (1 - c * c)
    assert (1 + b) / 2 < R(".756") and b * b < R(".261")


def test_native_endpoints():
    # Both ends occupied with both label orders allowed. This small
    # control uses the native generator on a separately supplied chain.
    for labels, base in [((4, 1), 0), ((5, 1), -3)]:
        n = 10
        order = [3, 4, 2, 5, 1, 6, 0, 7, 8]
        body = [labels[0]] + [0] * (n - 2) + [labels[1]]
        charge = {0: 0, 1: 1, 4: 0, 5: -3}
        field = base + np.cumsum([charge[x] for x in body])
        s = Sector([(j, j + 1) for j in order], dict(enumerate(body)), field[order])
        w = np.array(s.words)
        assert len(s.layers) < n - 1
        visits = [expm(-1j * s._generator(layer)) for layer in s.layers]
        ids = np.flatnonzero((w[:, 0] != 0) & (w[:, -1] != 0))
        bound = 25 / 49
        for t in range(len(visits)):
            y = np.eye(len(w))[:, ids]
            for gate in visits[t:] + visits[:t]:
                y = gate @ y
            assert np.linalg.norm(y[ids], 2) < bound
        # Hold the two boundary contacts but keep every electric wait.
        y = np.eye(len(w))[:, ids]
        for layer in s.layers:
            keep = [k for k in layer if order[k] not in (0, n - 2)]
            y = expm(-1j * s._generator(keep)) @ y
        np.testing.assert_allclose(
            y[ids].conj().T @ y[ids], np.eye(len(ids)), atol=1e-11, rtol=0
        )


def test_central_window():
    holders, slots = f.n.chart()
    assert len(holders) == 456 and (holders[188], holders[267]) == (
        1557806115,
        1557806451,
    )
    assert all(1 <= t <= 7 for t in slots)
    # A single moving gap with a nonempty fragment on each side.
    shared = set(range(456))
    for first in range(1, 456 - 267):
        shared.intersection_update(range(first, first + 267))
    assert shared == set(range(188, 268))
    # Leftmost and rightmost four cells may contain at most eight members.
    depth = 184
    period = 7
    stop = 2 * depth * period
    mid = stop // 2
    response = 80 + 2 * sum(6**j for j in range(1, depth + 1))
    assert (stop + 1) * response < 10**147
    # Each pass samples the current contact before and after the visit.
    # At each holder the next contact in the outward direction occurs
    # exactly once between consecutive visits of the current one.
    for offset in range(period):
        for start, step in [(187, -1), (267, 1)]:
            contacts = None
            for layer in range(depth):
                k = start + step * layer
                visit = (int(slots[k]) - offset - 1) % period + 1
                if contacts is None:
                    contacts = list(range(visit, stop + 1, period))
                else:
                    left, right = contacts[0], contacts[-1]
                    next_visit = left + 1 + (visit - left - 1) % period
                    assert left < next_visit < left + period
                    contacts = list(range(next_visit, right, period))
                assert len(contacts) == 2 * depth - layer
                assert contacts[0] <= mid <= contacts[-1]
