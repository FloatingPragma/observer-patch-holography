"""Check phase control, inclusive support, and the three-address interference term."""

from fractions import Fraction as Q
import json
from math import cos, pi
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...runner import check
from . import reach


def test_phase_reference():
    g = pi / 4
    h = g * np.array([[2, -1, -1], [-1, 1, 0], [-1, 0, 1]])
    for i in (1, 2):
        tip = np.diag(np.eye(3)[i])
        j = 1j * (h @ tip - tip @ h)
        v = (
            np.eye(3)[:, 0, None] + 1j * np.eye(3)[:, i, None] * np.array([1, -1])
        ) / np.sqrt(2)
        np.testing.assert_allclose(abs(v[:, 0]), abs(v[:, 1]))
        energy = np.diag(v.conj().T @ h @ v)
        assert abs(energy[0] - energy[1]) < 1e-12
        for t in np.linspace(0, 1, 65):
            x = expm(-1j * t * h) @ v
            change = np.diag(x.conj().T @ j @ x)
            expected = g * sum(k * cos(k * g * t) for k in (1, 2, 3)) / 3
            assert abs(change[0] - change[1] - expected) < 1e-12
            assert reach.current(Q(t), Q(t)) < expected


def test_replay_and_cones():
    r = reach.read()
    check(r, json.loads(Path(reach.__file__).with_suffix(".json").read_bytes()))
    assert reach.mass(Q(1)) == Q(19, 720)
    assert 0.00029 < r["difference"]["lower"] < 0.00030
    c = reach.invariant.chart()
    # Direct propagation of the available input origins. No ordering by scheduler.
    origins = {v: {v} for edge in c.seams for v in edge}
    for step in range(5):
        for recipient in r["recipients"]:
            for route in recipient["version_routes"]:
                assert (10 in origins[route[-1]]) == (step >= len(route) - 1)
        nxt = {v: o.copy() for v, o in origins.items()}
        for a, b in c.seams:
            nxt[a] |= origins[b]
            nxt[b] |= origins[a]
        origins = nxt
    # A face kick first reaches each matched receiver in the second field step.
    for pair, receiver in zip(reach.common.TIPS, reach.common.READERS, strict=True):
        source = np.array([e == pair for e in c.seams], dtype=float)
        cmat = np.array(
            [[f.get(i, 0) for f in c.curl] for i in range(len(source))], float
        )
        e = source.copy()
        flux = np.zeros(c.faces)
        for step in (1, 2):
            flux -= cmat.T @ e / 3
            e += cmat @ (flux / np.asarray(c.areas, float)) / 3
            expected = 0 if step == 1 else -2 / 135
            assert abs(e[c.index[receiver]] - expected) < 1e-13
