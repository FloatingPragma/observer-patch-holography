"""Exact end-response calibration and obstruction at observer 483."""

import json
import numpy as np
import sympy as sp

from . import branch_stress as m


def matrices():
    eye = sp.eye(6)
    u = eye
    bare = []
    measured = []
    layers = []
    for k, (i, j) in enumerate(m.j.EDGES):
        if k in (0, 2, 4):
            layers.append(u)
        v = eye[:, i] - eye[:, j]
        o = v * v.T / 2
        bare.append(o)
        measured.append((u.H * o * u).expand())
        u = ((eye - (1 + sp.I) * o) * u).expand()
    return u, bare, measured, layers


def test_five_end_settings_on_all_stationary_inputs():
    u, bare, signs, layers = matrices()
    # e0 cyclic means any stationary input is a linear combination of powers.
    powers = [sp.eye(6)]
    for _ in range(5):
        powers.append((powers[-1] * u).expand())
    assert sp.Matrix.hstack(*[a[:, 0] for a in powers]).det() == -sp.Rational(1, 256)
    effects = signs[1:3]
    for link, delay in [(1, 1), (2, 1), (1, 2)]:
        sign = sp.eye(6) - 2 * signs[link]
        stop = powers[delay]
        late = (stop.H * signs[link] * stop).expand()
        effects.append(((late + sign * late * sign) / 2).expand())
    held = [signs[0], sum(signs, sp.zeros(6))]

    # All entries are exact Gaussian rationals.
    def traces(bank):
        return sp.Matrix(
            [
                [sum(a * b for a, b in zip(v, h.T, strict=True)).expand() for h in bank]
                for v in powers
            ]
        )

    a = traces(effects)
    assert a * sp.Matrix([m.INNER, m.SUM]).T == traces(held)
    assert a.rank() == 5 and a[:, :4].rank() == 4


def test_same_end_marginals_and_missing_trace():
    u, bare, signs, layers = matrices()
    d = m.difference()
    y = sp.Matrix(d.real.astype(int)) + sp.I * sp.Matrix(d.imag.astype(int))
    assert np.array_equal(np.array(y.tolist(), complex), d)
    assert (u * y - y * u).expand() == sp.zeros(6) and y.H == y and y.trace() == 0
    assert y * sp.ones(6, 1) == sp.zeros(6, 1)
    z = sp.Symbol("z")
    assert y.charpoly(z).as_expr() == sp.expand(
        z * (z - 38) * (z**2 - 44 * z + 372) * (z**2 + 82 * z + 1338)
    )
    for a in layers:
        assert all((a * y * a.H * bare[e]).trace().expand() == 0 for e in [1, 2, 4])
    assert [(y * h).trace().expand() for h in signs] == [34, 0, 0, 0, 0]
    assert json.loads(m.j.OUT.read_bytes())["exact"]["local"][-1][
        "remaining_upper"
    ] == [246, 119, 34, 8, 2]


def test_positive_time_average_per_link():
    # Independent integer replay. The same wait distribution works for each link,
    # even though it was originally calibrated against only their sum.
    bank = m.marker.integer_bank().reshape(24, 5, 72).transpose(1, 0, 2)
    common = np.array(m.marker.COMMON, dtype=object)
    smooth = np.array(m.marker.SMOOTH, dtype=object)
    assert min(smooth) > 0 and sum(smooth) == 8 * sum(common)
    avg = common @ bank[:, :21]
    assert np.array_equal(avg, common @ bank[:, 1:22])
    assert np.array_equal(8 * avg, smooth @ bank)


def test_native_end_and_interior_records():
    data = m.read()
    assert data == json.loads(m.OUT.read_bytes())
    arms = data["rows"]
    for name in ("plus", "minus", "uniform"):
        assert arms[name]["predicted"] == arms[name]["direct"]
    assert arms["moving_291"]["predicted"][0] == -3 * m.UNIT
    assert arms["moving_291"]["direct"][0] == 0
    a, b = arms["plus"], arms["minus"]
    assert a["ordinary"][1:] == b["ordinary"][1:]
    assert abs((b["ordinary"][0] - a["ordinary"][0]) / m.UNIT - 17 / 360) < 1e-10
    assert abs((b["walls"][2] - a["walls"][2]) / m.UNIT - 13 / 2880) < 1e-10
