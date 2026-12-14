"""Replay direct and transposed comparisons in the full face field."""

from fractions import Fraction as F
import json
from math import factorial

import numpy as np
from scipy.sparse import coo_matrix

from . import word_ranges as r


def test_replay():
    data = json.loads(r.OUT.read_bytes())
    assert data == r.read()
    assert data["owners"][0] == 482
    assert len(data["pairs"]) == 55
    assert data["proper_area_loss"] is data["proper_tick"] is None


def test_field():
    # Independent free replay. No path lengths or gains enter a mirror.
    c = r.chart()
    data = json.loads(r.OUT.read_bytes())
    for f, o in zip(data["aperture"], data["owners"], strict=True):
        assert any(o in c.seams[j] for j in c.curl[f])
    edges = [(j, f, sign) for j, sides in enumerate(c.sides) for f, sign in sides]
    i, k, x = zip(*edges, strict=True)
    incidence = coo_matrix((x, (i, k)), shape=(len(c.seams), c.faces)).tocsr()
    assert incidence[data["holders_incident_seams"]].count_nonzero() == 0
    area = np.array(c.areas, float)[:, None]
    pairs = dict(data["pairs"])
    pairs.update({f"{j}-{r.CONTROL}": v for j, v in data["control"].items()})
    checks = []
    for name, (stop, val) in pairs.items():
        a, b = map(int, name.split("-"))
        for j, k in ((a, b), (b, a)):
            checks.append((j, k, stop, float(F(val))))
    send, mirror, _, _ = zip(*checks, strict=True)
    col = np.arange(len(send))
    q = np.zeros((c.faces, len(send)))
    q[send, col] = 1
    field = incidence @ q
    p = np.zeros_like(q)
    laplace = incidence.T @ incidence
    for active in (False, True):
        # Start each mirror choice independently. This evolves q and raw flux p.
        v = q.copy()
        flux = p.copy()
        y = []
        for _ in range(4):
            flux -= laplace @ v / 3
            v += flux / (3 * area)
            if active:
                v[mirror, col] += flux[mirror, col]
            y.append(flux[send, col].copy())
        if not active:
            baseline = np.array(y)
    measured = np.array(y) - baseline
    for j, (_, _, stop, val) in enumerate(checks):
        assert abs(measured[: stop - 1, j]).max() < 1e-12
        assert abs(measured[stop - 1, j] - val) < 1e-12
        assert val >= 1 / 351**2
    # Gradient against all flux drives is zero, independently of the colours.
    potentials = r.shared_relays.POTENTIAL[4]
    fixed = np.array([potentials.get(a, 0) - potentials.get(b, 0) for a, b in c.seams])
    assert not (incidence.T @ fixed).any()
    assert not field[data["holders_incident_seams"]].any()


def test_geometry():
    # Gram trace bound. At c=1/6, the diagonal and required lower bound coincide.
    c = F(1, 6)
    assert 10 * (1 - c) * 2 == 100 * (F(1, 3) - c)
    # Prove cosh(1.401) > 1+(5/6)sinh(1)^2 by positive series with geometric tail.
    z = F(1401, 1000)
    left = sum(z ** (2 * i) / factorial(2 * i) for i in range(7))
    ch2 = sum(F(2 ** (2 * i), factorial(2 * i)) for i in range(7))
    ch2 += F(2**14, factorial(14)) * F(60, 59)
    assert left > 1 + F(5, 12) * (ch2 - 1)
    assert (3 - F(19, 100)) / 2 > z
    # Independently build triangles from Cartesian points and compare area and volume.
    volumes = []
    for k in [F(1), F(21, 20)]:
        d = r.tetra(k)
        assert F(1, 4) < d["radius"] < 1
        assert all(F(9, 4) < q < 4 for q in d["edges"])
        v = (
            0.56
            * np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]])
            * [float(k), 1 / float(k), 1]
        )
        a, b, c = v[1:] - v[0]
        assert abs(4 * np.linalg.norm(np.cross(a, b)) ** 2 - float(d["area"])) < 1e-12
        assert abs((np.linalg.det([a, b, c]) / 6) ** 2 - float(d["volume"])) < 1e-12
        volumes.append(d["volume"])
    assert len(set(volumes)) == 1
