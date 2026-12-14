"""Independent all-input moment, same-pair and retained-clock checks."""

import json
from math import log

import numpy as np
import sympy as sp

from . import patch_balance as m


def test_moment_curvature():
    # x = B*t, with t>0. Check the global minimum and its sign symbolically.
    t, b, z = sp.symbols("t b z", positive=True)
    r = 1 / sp.sqrt(7)
    p = 1 / (1 + 2 * b)
    f = (1 - p + p * b * t) ** 2 - (10 + 8 * t ** (1 - r) + 8 * t ** (1 + r)) / z
    sign = 8 * r * (1 - r**2) * (t**r - t ** (-r)) / (t**2 * z)
    assert sp.simplify(f.diff(t, 3) - sign) == 0
    low = sp.simplify(f.diff(t, 2).subs(t, 1))
    assert sp.simplify(low - 2 * b**2 * p**2 + 16 / (7 * z)) == 0
    # z≥10+16/b by AM-GM. The polynomial is positive on b≥1.
    assert sp.expand(sp.cancel((low * 7 * z / (2 * p**2)).subs(z, 10 + 16 / b))) == (
        38 * b**2 + 80 * b - 8
    )


def test_exterior_and_pair_identity():
    data = m.run()
    m.c.d.check(data, json.loads(m.OUT.read_bytes()))
    assert data["physical_area"] is data["proper_volume"] is None
    rows = data["stationary"]
    visits = m.c.a.layer_matrices()
    f, *_ = m.c.d.setup(visits)
    branches = list(m.c.d.branches(f))
    for key, row in rows.items():
        v = np.array(row["weights"])
        _, four, six = row["outside_0"]
        alt = m.e.exterior(four, six)
        np.testing.assert_allclose(v, alt["inferred_weights"], atol=1e-14, rtol=0)
        rho = sum(x * y for x, y in zip(v, branches, strict=True))
        np.testing.assert_allclose(f @ rho @ f.conj().T, rho, atol=2e-14)
        p = v @ m.c.SPECTRUM
        for u in [np.eye(27), visits[0]]:
            for j in (0, 1):
                pair = m.c.a.pair(u @ rho @ u.conj().T, j)
                np.testing.assert_allclose(
                    pair,
                    (1 - p) * m.c.a.EVEN / 6 + p * m.c.a.ODD / 3,
                    atol=2e-14,
                    rtol=0,
                )
    u, v = rows["uniform"], rows["same_adjacent"]
    assert abs(u["pair_change"] - v["pair_change"]) < 1e-13
    assert v["outside_0"][1] - u["outside_0"][1] > 0.074
    for trial, lo, hi in ((u, 0.0097, 0.010), (v, 0.262, 0.268)):
        a, b = trial["allowance_interval"]
        assert lo < a < trial["allowance"] < b < hi
    # Independent check using full 26-channel KL and a two-channel KL.
    for key in ("uniform", "same_adjacent"):
        w, ref = [np.array(rows[k]["weights"]) for k in (key, "reference")]
        p, q = w @ m.c.SPECTRUM, ref @ m.c.SPECTRUM
        d = w @ np.log(w / ref) - 2 * (
            p * log(p / q) + (1 - p) * log((1 - p) / (1 - q))
        )
        assert abs(d - rows[key]["allowance"]) < 1e-13


def test_coherent_counterexample_with_all_clock_labels():
    f, q, x, y = m.c.d.setup(m.c.a.layer_matrices())
    _, w = m.c.prepare()
    branches = list(m.c.d.branches(f))
    ref = sum(a * b for a, b in zip(w, branches, strict=True))
    change = (x - q) / (128 * m.c.d.NORM)
    assert np.linalg.eigvalsh(ref + change)[0] > -1e-14
    assert np.linalg.norm(change) > 0.03
    for rank, branch in zip(m.c.RANKS, branches, strict=True):
        p = branch * rank
        np.testing.assert_allclose(p @ change @ p, 0, atol=1e-14)
    data = m.control(w, branches, f, q, x, y)

    def h(pair):
        a = np.linalg.eigvalsh(pair)
        return -a @ np.log(a)

    for j, sign in enumerate((x, y)):
        average = np.zeros_like(x, complex)
        loss = h(m.c.a.pair(ref, j))
        for k, weight in enumerate(m.AGES):
            u = np.linalg.matrix_power(f, k)
            average += weight * (u.conj().T @ sign @ u)
            pair = m.c.a.pair(u @ (ref + change) @ u.conj().T, j)
            loss -= weight * h(pair)
        np.testing.assert_allclose(average, q, atol=2e-14, rtol=0)
        assert abs(loss - data["lost_if_pooled"][j]) < 1e-14
        assert loss > 0.005
