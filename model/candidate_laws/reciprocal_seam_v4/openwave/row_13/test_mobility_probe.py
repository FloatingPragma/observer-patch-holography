"""Compare the integer witness with unrestricted native propagation on the mobile nine."""

from fractions import Fraction as R
import json
from math import factorial

import numpy as np
import pytest

from . import mobility_probe as m

record = json.loads(m.OUT.read_bytes())


def test_integer_replay():
    assert m.read() == record
    # Same local Horner and integer rounding bounds as whole_sweep, one column here.
    assert 2 * 12600 < 159**2
    assert 2 * 12600 * (2 * m.Q // 4096) ** 2 < 2**63
    assert 4 * m.Q**2 < 2**63
    assert R(25 + 55 * 8, m.f.F) + R(4**37, factorial(37)) + R(8, m.Q) < R(1, 10**8)
    assert 69 * (R(101, 10**10) + R(159, m.Q)) < R(11, 10**6)
    # Worst vacancy exchange. Resolution bounds for all 1260 internal directions.
    assert R(1, 2) / (1 + (R(27, 216) / R(785, 1000)) ** 2) > R(487, 1000)
    assert R(487, 1000) ** 9 > R(154, 10**5)
    assert R(487, 1000) ** 18 / 2 > R(118, 10**8)
    for name in "NP":
        for row in record[name]:
            assert len(set(row["words"])) == 36
            unit = record["unit"]
            for a, b in row["amplitude"]:
                rate = R(a * a + b * b, unit * unit)
                assert R(111, 10**6) ** 2 < rate < R(6622, 10**6) ** 2
            assert R(6633, 10**6) ** 2 < R(44, 10**6)


@pytest.mark.parametrize("name", ["N", "P"])
def test_native_without_route_or_intermediate_observations(name):
    data = m.f.guide(name)
    w = data[0]
    g = m.f.a.c.Positive(data)
    even = np.eye(5)
    for j in (0, 2, 4):
        even = even @ (np.eye(5) + g.signs[j]) / 2
    assert np.linalg.matrix_rank(even, tol=1e-10) == 1
    ray = np.linalg.eigh(even)[1][:, -1]
    assert abs(ray @ g.det) < 1e-12
    steps = [g.layer(row) for row in m.f.s.LAYERS]
    blocked = g.layer((8, 0))
    for h, n, row in zip((9, 0), (13, 21), record[name], strict=True):
        assert len(row["vacancy"]) == n + 1
        assert sum(1 + len(m.f.s.LAYERS[(2 + k) % 4]) for k in range(n)) <= 69
        initial = m.words(w, h)
        final = m.words(w, 9 - h)
        x = np.zeros((len(w), 5, len(initial)), complex)
        x[initial] = ray[:, None] * np.eye(len(initial))[:, None, :]
        free = x.reshape(-1, 36)
        off = free[:, :1]
        end = w[:, 9 - h] == 0
        for k in range(n):
            j = (2 + k) % 4
            free = steps[j] @ free
            off = (blocked if j == 2 else steps[j]) @ off
            if k < n - 1:
                assert np.linalg.norm(free.reshape(-1, 5, 36)[end]) < 1e-13
        assert np.linalg.norm(off.reshape(-1, 5)[end]) < 1e-13
        output = free.reshape(-1, 5, 36)
        z = output[end].reshape(-1, 36)
        gram = z.conj().T @ z
        rates = np.linalg.eigvalsh(gram)
        assert rates.min() > 0.00154 and rates.max() < 1 / 512
        # Two fresh copies, orthogonal input words, antisymmetric detector.
        odd = np.linalg.norm(z[:, 0, None] * z[:, 1] - z[:, 1, None] * z[:, 0]) ** 2 / 4
        assert abs(odd - np.linalg.det(gram[:2, :2]) / 2) < 1e-14
        assert odd > 1.18e-6
        observed = np.einsum("i,xij->xj", ray, output[final]).diagonal()
        fixed = np.array([complex(a, b) for a, b in row["amplitude"]]) / m.Q
        assert np.max(abs(observed - fixed)) < 11e-6
        delta = 0 if name == "N" else (9 if h else -9)
        assert set(row["electric_delta_108"]) == {delta}
        q = np.array([0, 1, 1, 1, 0, -3])[w]
        assert np.all((q[final] - q[initial]) @ np.arange(10) == delta // 3)


def test_round_trip():
    from . import mobility_probe_round as r

    data = r.read()
    assert data == json.loads(r.OUT.read_bytes())
    e = R(125, 10**7)
    assert 78 * (R(101, 10**10) + R(159, m.Q)) + R(2, m.Q) < e
    assert R(442, 10**4) ** 2 > R(1, 512)
    y, z = R(251, 10**7), R(112, 10**8)
    assert 2 * e + e**2 + R(2, m.Q) < y
    assert 2 * R(442, 10**4) * e + e**2 + R(2, m.Q) < z
    # Compare the fully free frequency with the arm that flips the arrival phase.
    error = 4 * ((y + z) * R(34, 10**5) + z * R(41, 1000) + (y + z) * z)
    assert error < R(23, 10**8)
    for name, controls in (("N", [17, 24]), ("P", [7, 25])):
        for row, j in zip(data[name], controls, strict=True):
            assert row["turn"] in (13, 21)
            assert row["return_at"] == 37
            for a, b in row["reverse"]:
                assert R(a * a + b * b, m.Q**2) > R(108, 10**6) ** 2
            for a, b in row["vacancy"]:
                assert R(46, 10**7) ** 2 < R(a * a + b * b, m.Q**2) < R(34, 10**5) ** 2
            a, b = row["vacancy"][j]
            c, d = row["free"][j]
            assert R((c - a) ** 2 + (d - b) ** 2, m.Q**2) < R(41, 1000) ** 2
            change = R(4 * ((c - a) * a + (d - b) * b), m.Q**2)
            assert abs(change) - error > R(56, 10**7)


@pytest.mark.parametrize("name,choices", [("N", (17, 24)), ("P", (7, 25))])
def test_forward_phase_comparison(name, choices):
    """No backwards propagation. Directly apply the changed phase in the control."""
    from . import mobility_probe_round as r

    rows = json.loads(r.OUT.read_bytes())[name]
    data = m.f.guide(name)
    w = data[0]
    g = m.f.a.c.Positive(data)
    even = np.eye(5)
    for j in (0, 2, 4):
        even = even @ (np.eye(5) + g.signs[j]) / 2
    ray = np.linalg.eigh(even)[1][:, -1]
    steps = [g.layer(row) for row in m.f.s.LAYERS]
    for row, j in zip(rows, choices, strict=True):
        h = row["initial_hole"]
        initial = m.words(w, h)[j]
        final = m.words(w, 9 - h)[j]
        x = np.zeros((len(w), 5, 4), complex)
        x[initial] = ray[:, None]
        for k in range(37):
            x = (steps[(2 + k) % 4] @ x.reshape(-1, 4)).reshape(-1, 5, 4)
            if k + 1 == row["turn"]:
                end = w[:, 9 - h] == 0
                x[end, :, 1] *= -1
                x[~end, :, 2] = 0
                x[..., 3] = 0
                x[final, :, 3] = ray
        free, flip, through, reverse = ray @ x[initial]
        assert abs(free - flip - 2 * through) < 1e-13
        assert abs(abs(free) ** 2 - abs(flip) ** 2) > 5.6e-6
        assert abs(through - complex(*row["vacancy"][j]) / m.Q) < 1.12e-6
        assert abs(reverse - complex(*row["reverse"][j]) / m.Q) < 1.25e-5
