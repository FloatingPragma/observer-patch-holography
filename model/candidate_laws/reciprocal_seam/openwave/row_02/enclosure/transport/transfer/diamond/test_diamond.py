"""Independent checks of the regional charge comparison."""

from fractions import Fraction as F
from math import isclose, log
import json

import numpy as np
import sympy as sp

from . import measure as m


def records():
    return json.loads(m.OUT.read_bytes())


def test_replay():
    data = records()
    assert data == m.run()
    assert data["equal_work_triplets"] == ["012", "024", "135", "345"]
    assert isclose(data["residual_nats"]["score"], log(3 / 2) / 2)
    assert isclose(data["residual_nats"]["dephased"], log(4 / 3))


def test_orders_and_matrix_logs():
    # A double on the rim has to split on its spoke before meeting
    # either vacant rim neighbour. At a leaf all outside stocks here
    # have load one, so a leaf double can wait.
    chart = json.loads(m.sharp.OUTPUT.read_bytes())["chart"]
    r = chart["ranks"]
    assert all(v == 1 for i, _, _, v in chart["exterior"] if i in (6, 8))
    for key, row in records()["comparisons"].items():
        for seat, end in zip(
            (row["sender"], row["receiver"]), row["endpoints"], strict=True
        ):
            if seat in row["leaves"]:
                assert end["block"] == [["1"]]
                continue
            assert key == "0/135"
            allowed = [[0, 6]]
            if r[seat + 6] < min(r[seat], r[(seat - 1) % 6]):
                allowed.append([6, 0])
            assert end["orders"] == allowed
            density = np.array([[float(F(v)) for v in s] for s in end["block"]])
            eigen, axes = np.linalg.eigh(density)
            assert isclose(-float(axes[0] ** 2 @ np.log(eigen)), end["score"])
            assert isclose(-log(density[0, 0]), end["dephased"])
            even, odd = map(F, end["even_odd"])
            assert even + odd == 1
            assert isclose(
                float(odd),
                float(np.array([1, -1]) @ density @ [1, -1]) / (2 * np.trace(density)),
            )
            assert odd > F(1, 2)


def test_independent_gradients_and_minimal_contrast():
    # Solve 12 divergence equations with zero circulation by a pinned potential.
    d = sp.zeros(12, 12)
    for i in range(6):
        d[i, i] = d[i, i + 6] = 1
        d[(i + 1) % 6, i] = d[i + 6, i + 6] = -1
    lift = d[:-1, :].T * (d[:-1, :] * d[:-1, :].T).inv()
    design = []
    rows = records()["comparisons"]
    for row in rows.values():
        for seat, name in [(row["sender"], "first"), (row["receiver"], "last")]:
            q = sp.zeros(12, 1)
            q[seat] = -3
            for i in row["leaves"]:
                q[i + 6] = 1
            assert list(lift * q[:-1, :]) == list(map(F, row[name]))
        design.append(row["squares"] + [int(row["sender"] == j) for j in (0, 2, 3, 4)])
    matrix = sp.Matrix(design)
    assert matrix.rank() == 7
    (v,) = matrix.T.nullspace()
    assert all(v)
    # The sole linear check is lost if any of these eight changes is absent.
    assert v / v[1] == sp.Matrix(
        [m.residual({i: int(i == k) for i in rows}) for k in rows]
    )


def test_arbitrary_weights_and_injected_prices():
    rows = records()["comparisons"]
    w = sp.symbols("w:6")
    bias = sp.symbols("b:6")
    v = {
        key: bias[r["sender"]]
        + sum(a * b for a, b in zip(w, r["squares"], strict=True)) / 36
        for key, r in rows.items()
    }
    assert sp.expand(m.residual(v)) == 0
    v["3/012"] += F(1, 20)
    assert sp.expand(m.residual(v)) == -F(1, 10)
    for v in records()["planted"]:
        changes = {k: F(value) for k, value in v["changes"].items()}
        assert m.residual(changes) == 0
        assert changes["0/135"] - changes["0/024"] == F(v["gain"]) / 24
        assert changes["0/024"] / F(v["gain"]) - F(1, 24) == F(v["recovered"])


def test_partial_marking_and_delayed_parity():
    from math import cos

    blocks = records()["comparisons"]["0/135"]["endpoints"]
    for k, end in zip((2, 1), blocks, strict=True):
        a = np.array([[float(F(v)) for v in s] for s in end["block"]])
        val, basis = np.linalg.eigh(a)
        flow = (basis * np.exp(38j * np.log(val))) @ basis.T
        assert np.allclose(flow @ a @ flow.conj().T, a)
        odd = np.array([1.0, -1.0]) / np.sqrt(2)
        wait = np.diag([1, np.exp(-38j * (3**2 / 36) / 3)])

        def rate(x):
            return float((odd @ wait @ x @ wait.conj().T @ odd).real / np.trace(a))

        assert isclose(rate(a), 0.5 + k * cos(38 / 12) / (2 * (2 + k)))
        assert rate(a) < 0.34 and isclose(rate(np.diag(np.diag(a))), 0.5)
        for phase in (0, 1.7):
            for keep in (0, 0.25, 0.5, 1):
                x = a.astype(complex)
                x[0, 1] *= keep * np.exp(1j * phase)
                x[1, 0] = x[0, 1].conjugate()
                v, axes = np.linalg.eigh(x)
                score = -(abs(axes[0]) ** 2 @ np.log(v))
                assert isclose(score, -log(float(np.linalg.det(x).real)) / 2)
                assert 1 + k - 1e-12 <= np.prod(v) <= (1 + k / 2) ** 2 + 1e-12
