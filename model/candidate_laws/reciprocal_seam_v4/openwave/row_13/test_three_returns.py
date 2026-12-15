"""Validate the two-sided cuts against the registered generator and exact products."""

from fractions import Fraction
from itertools import product
import json
from math import prod

import numpy as np
import pytest
from scipy.linalg import expm

from ...dynamics import Sector, CHARGE_THIRDS
from . import three_returns as t


@pytest.mark.parametrize("field,weak", [(2, -3), (-4, 0), (-1, -3)])
def test_native(field, weak):
    order = [1, 5, 3, 4, 2, 0]
    n = len(order) + 1
    labels = [4 if weak == 0 else 5, 1, 1, 0, 0, 0, 0]
    q = np.array(CHARGE_THIRDS)[labels]
    flux = field + np.cumsum(q)
    s = Sector([(i, i + 1) for i in order], dict(enumerate(labels)), flux[order])
    assert np.allclose(s.exterior[1:-1], 0)
    slots = np.zeros(n - 1, int)
    u = np.eye(len(s.words), dtype=complex)
    for i in range(7):
        edges = s.layers[i] if i < len(s.layers) else ()
        for k in edges:
            slots[order[k]] = i + 1
        u = expm(-1j * s._generator(edges)) @ u
    # The single-cluster calculation drops the constant final field square.
    u *= np.exp(7j * (n - 1) * flux[-1] ** 2 / 108)
    # Verify equal positive colours on the even pair. The weak label
    # and both positives can exchange with vacancies.
    model = t.diagram(slots, n)
    table, selected, _ = model
    lookup = {w: i for i, w in enumerate(s.words)}

    def address(row):
        x = [0] * n
        for j, pos in enumerate(row[:3]):
            x[pos] = labels[0] if j == row[-1] else 1
        return lookup[tuple(x)]

    ids = [address(row) for row in table[selected]]
    v = np.eye(len(s.words), dtype=complex)[:, ids]
    for x in t.returns(model, field, weak, 3):
        v = u @ v
        np.testing.assert_allclose(x.toarray(), v[ids], atol=3e-13, rtol=0)
        bound = t.ceiling(x)
        exact = np.linalg.norm(v[ids], ord=2)
        assert exact < bound / t.UNIT < exact + 0.00031


def test_independent_cones():
    data, s = t.chart()
    saved = json.loads(t.OUT.read_bytes())
    assert data["manifest"] == saved["manifest"]
    assert saved["boundary_holders"] == [data["holders"][1], data["holders"][-1]]
    # Propagate the full table of all one-site reachability relations.
    for d, row in zip([1, -1], saved["cones"], strict=True):
        reach = np.eye(456, dtype=bool)
        for step in range(21):
            edges = np.flatnonzero(s == 1 + (step if d == 1 else -1 - step) % 7)
            a = reach[:, edges] | reach[:, edges + 1]
            reach[:, edges] = a
            reach[:, edges + 1] = a
        combined = reach[:-2] | reach[1:-1] | reach[2:]
        assert (
            np.max(abs(np.diff(np.nonzero(reach), axis=0)))
            == row["reach"]
            < saved["wall"]
        )
        assert 2 * row["reach"] < saved["gaps"]
        lo = combined.argmax(1)
        hi = 456 - combined[:, ::-1].argmax(1)
        assert np.max(hi - lo) == row["width"]
        # Supply a packed preparation at the middle stop by inverting
        # three sweeps. Either half of the seven-stop comparison fits
        # within separate boxes. All intermediate moves and stays fit too.
        starts = np.array([72, 203, 367])
        assert np.all(hi[starts] - lo[starts] <= 23)
        assert np.all(lo[starts[1:]] - hi[starts[:-1]] >= saved["gaps"])
        assert min(lo[72], 456 - hi[367]) >= saved["wall"]


def test_energy_factorization():
    for side in "NP":
        for row in t.orders(side):
            for pos in product(range(3), repeat=3):
                word = np.zeros(456, int)
                drop = 0
                for (rank, e, w), j, start in zip(
                    row, pos, (22, 200, 430), strict=True
                ):
                    sites = np.array([start, start + 2, start + 8])
                    q = np.ones(3, int)
                    q[j] = w
                    word[sites] = q
                    after = q.cumsum() + e
                    drop -= (after**2 - (after - q) ** 2) @ sites
                assert sum((word.cumsum() + row[0][1]) ** 2) == drop


def test_seven_stop_bound_and_control():
    saved = json.loads(t.OUT.read_bytes())
    tab = {(r["rank"], r["incoming"], r["weak"]): r["norms"] for r in saved["bounds"]}
    for side in "NP":
        cert = saved["results"][side]
        for row, nums in zip(t.orders(side), cert["products"], strict=True):
            assert nums == [prod(tab[k][j] for k in row) for j in range(6)]
            z = [Fraction(n, t.UNIT**3) for n in nums]
            assert all(0 < x < 1 for x in z)
            limit = Fraction(cert["maximum_thousandths"], 1000)
            t.prove(z, limit)
            v = np.array([1.0, *map(float, z)])
            idx = np.arange(7)
            assert (
                np.linalg.eigvalsh(v[abs(idx[:, None] - idx)])[-1]
                < 7 * float(limit)
                < 3.5
            )
    # Keeping electric phases but holding exchanges leaves the entire
    # question invariant. Then every return norm is one.
    with pytest.raises(AssertionError):
        t.prove([Fraction(1)] * 6, Fraction(1, 2))
