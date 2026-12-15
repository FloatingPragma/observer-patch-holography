"""Direct sign mixture, terminal signs and an independent echo propagation."""

import json
import numpy as np

from . import mark_echo as m
from ..row_27 import probe_change as p


def test_sharp_effect_bound():
    for loads in ([0.17], [0.05, 0.09], [0.11, 0.04, 0.01, 0.09]):
        for t in (0.0, 1e-5, 0.7, 30.0):

            def branch(sign):
                v = np.ones(1)
                for a in loads:
                    v = np.kron(v, [1, -1j * sign * np.sqrt(t * a)]) / np.sqrt(
                        1 + t * a
                    )
                return np.outer(v, v.conj())

            change = (branch(1) + branch(-1)) / 2
            change[0, 0] -= 1
            exact, bound = m.distinguish(loads, t)
            assert abs(np.maximum(0, np.linalg.eigvalsh(change)).sum() - exact) < 2e-15
            assert exact <= t * bound + 1e-15
            if t == 1e-5:
                assert abs(exact / t - bound) < 1e-6


def late(x, side):
    # Only the two 1-->3 settings can leave a 2 after two hits. All others
    # return at the blank conditional rate 1/16 at the last stop.
    start = int(side > 0)
    sender = m.f.SENDER
    relay = sender + side
    y = p.launch(None) * 0
    y[: p.SIZE, p.EMPTY] = x
    y = p.advance(y, 0, start)
    for n in (start, start + 2):
        y = p.advance(p.rotate(y, sender, np.pi / 2), n, n + 1)
        y[:, np.arange(p.SIZE + 1) != relay] = 0
        if n == start:
            y[:, p.EMPTY], y[:, relay] = y[:, relay].copy(), 0
            y = p.advance(y, n + 1, n + 2)
    final = p.advance(y, start + 3, start + 7)[:, sender]
    return (np.vdot(final, final) - np.vdot(y, y) / 16).real / 4


def test_sweep_energy_and_marker_shape():
    centre, origin, pulse, price = m.packet()
    table = m.report()
    rows = json.loads(m.s.OUT.read_bytes())["pulses"]
    arm = next(r for r in rows if (r["sweeps_per_unit"], r["width"]) == (m.N, m.WIDTH))
    stops = np.arange(arm["first_stop"], arm["last_stop"] + 1)
    h2 = m.s.read(m.N, arm["empty"], np.array(arm["agreement"]))
    assert abs(arm["empty"] - table["blank"]) < 1e-13
    assert abs(price - np.pi * h2.sum() / m.N) < 1e-9
    assert abs(table["E"] - np.pi * (m.s.ORIGIN + stops / m.N) @ h2 / m.N) < 1e-9
    assert centre == 360
    for item in table["controls"]:
        side = item["side"]
        for op, rate in zip(
            m.effects(side)[:3], [1 / 16, 1 / 64, 1 / 128], strict=True
        ):
            np.testing.assert_array_equal(op, rate * np.eye(p.SIZE + 1))
        j = origin - p.START
        slope = sum(late(x, side) for x in pulse[:, j : j + p.SIZE])
        assert abs(item["late_slope"] - slope) < 2e-14 and side * slope > 6e-6


def test_receipt():
    table = json.loads(m.OUT.read_bytes())
    got = m.report()
    for a, b in zip(got.pop("controls"), table.pop("controls"), strict=True):
        for k, v in a.items():
            np.testing.assert_allclose(v, b[k], atol=2e-14, rtol=0)
    assert got.pop("scope") == table.pop("scope")
    for k, v in got.items():
        np.testing.assert_allclose(v, table[k], rtol=2e-12, atol=0)
