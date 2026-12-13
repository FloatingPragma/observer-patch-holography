"""Mobile nine terminal and actual two-record comparisons."""

import json
from pathlib import Path

import numpy as np

from . import mobile_nine as m

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
BASE = json.loads(Path(m.s.__file__).with_suffix(".json").read_bytes())
ERR = 12e-6


def form(r):
    a, b, c, d = np.asarray(r) / m.s.UNIT
    z = (c - (a + b) / 2) - 1j * (d - (a + b) / 2)
    return np.array([[a, z], [z.conjugate(), b]])


def above(a, x, err=ERR):
    assert np.linalg.eigvalsh(a)[0] > x + err


def test_replay():
    m.verify(m.read(), DATA)


def test_all_inputs():
    for row in DATA["panels"]:
        a = {k: form(v) for k, v in row.items()}
        above(a["tag"], 0.547)
        above(a["straddle"], 0.105)
        for side in ("left", "right"):
            above(a[side], 0.312)
            above(a[side + "_tag"], 0.158)
            above(a[side + "_tag"] - 0.5 * a[side + "_layout"], 0.061, 1.5 * ERR)
            above(a[side + "_core"], 0.025)
            above(-a[side + "_shell"], 0.036, 2 * ERR)
            above(a[side + "_tag_core"], 0.013)
            above(-a[side + "_tag_shell"], 0.009, 2 * ERR)


def test_both_crossings():
    for row in DATA["paired"]:
        results = list(map(form, row["by_upper"]))
        for a in results:
            above(a, 0.00031)
        above(sum(results), 0.0256, 3 * ERR)
        above(form(row["core"]), 0.0029)


def test_motion():
    port = 2 * np.array(BASE["return_ports"]) / m.s.UNIT - 1
    z = port[:, 0] + 1j * port[:, 1]
    gap = np.angle(z[1] / z[0])
    assert 2 * np.pi / 27 < gap - 1e-6 < gap + 1e-6 < 0.234
    start = DATA["panels"][0]
    for side, opposite, sign in [("left", "right", 1), ("right", "left", -1)]:
        place = form(start[side])
        tag = form(start[side + "_tag"]) - form(start[opposite + "_tag"])
        for score, floor in [(place, 0.670), (tag, 0.211)]:
            # At some stop the relative phase is within .117 of sign*i.
            u = score.trace().real / 2
            c = score[0, 1] * sign * 1j
            assert c.real > 0
            assert (
                u + c.real * (1 - 0.117**2 / 2) - abs(c.imag) * 0.117 > floor + 2 * ERR
            )
        assert abs(tag.trace() / 2) + 2 * ERR < 0.006
    for row in DATA["motion"]:
        n = row["sweeps"]
        vec = np.array([1, 1j * np.exp(1j * gap * n)]) / np.sqrt(2)
        for key, freq in start.items():
            assert abs(vec.conj() @ form(freq) @ vec - row[key] / m.s.UNIT) < 3e-7


def test_independent_divisions():
    price = 32 * form(BASE["duration"])
    assert np.linalg.eigvalsh(price)[-1] + 32 * ERR < 3.093
    assert price.diagonal().real.max() + 32 * ERR < 3.069
    for row in DATA["divisions"]:
        halves = [row["left"], row["right"]]
        assert all(h["chord"] > 680000 for h in halves)
        for key, floor in [("sweep", 3.265), ("stationary", 4.105)]:
            assert sum(h[key] for h in halves) / m.s.UNIT > floor + 2e-5
    # Every assignment with a determinant on each of two triples passes
    # the three even signs with probability either 0 or 1/2.
    from ..row_15.nine_meter import determinants

    g = m.s.Guide()
    even = np.eye(5)
    for j in (0, 2, 4):
        even = even @ (np.eye(5) + g.signs[j]) / 2
    assert np.linalg.norm(even @ g.det) < 1e-12
    yes = np.sort(np.linalg.norm(even @ determinants(g), axis=0) ** 2)
    np.testing.assert_allclose(yes, [0] * 6 + [0.5] * 4, atol=1e-12, rtol=0)
