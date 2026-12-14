"""Uniform active exposure, the necessary spatial correction and a matched pair."""

from fractions import Fraction as F
from itertools import product
import json

import numpy as np

from . import source_transport as t


def test_temporal_end_term():
    # Use only the one-step current law, reflecting after each visit.
    q0, q1, q2, q3, q4, inner = np.eye(6, dtype=int)
    q = np.array([q0, q1, q2, q3, q4])
    twice_next = np.array(
        [
            2 * q3 - 2 * inner,
            2 * q4 + 2 * inner,
            2 * q1 + 2 * inner - q0,
            2 * q2 + q0 - 2 * inner,
            2 * q0,
        ]
    )
    r = np.array([2, -1, 0, 1, -2])
    assert np.array_equal(
        2 * q.sum(axis=0), 9 * q0 + 8 * inner + r @ (twice_next - 2 * q)
    )
    # Raw repeats and independent local branch readouts.
    data = json.loads(t.OUT.read_bytes())
    for row in data["cases"].values():
        local = np.array(row["local"])
        local[1::2] = local[1::2, ::-1]
        rates = 3 * data["unit"] - 4 * np.array(row["repeat"][:4])
        assert np.array_equal(
            local[:4].sum(axis=1), rates @ [9, 4] + np.diff(local @ r)
        )


def test_stationary_directions():
    # Three previously deposited trials. Independent repeat uncertainty
    # including digitization. Uniform change fixes the affine calibration,
    # then the second harmonic tests it.
    data = json.loads(t.src.OUT.read_bytes())

    def angles(name):
        r = data["trials"][name]
        return [3 - 4 * F(r["repeats"][j][0], data["unit"]) for j in (0, 2)]

    x, y = angles("reference")
    u, v = angles("uniform")
    a, b = angles("second_harmonic")
    assert x == y < u == v
    eps = F(".000010001")
    # The determinant is affine in each independent frequency.
    for signs in product((-1, 1), repeat=6):
        r, s, t1, t2, m, n = (
            p + 4 * eps * e for p, e in zip((x, y, u, v, a, b), signs, strict=True)
        )
        assert (t1 - r) * (n - s) - (t2 - s) * (m - r) > F(".0047")
    assert F(5, 2) * (b - a - 8 * eps) > F(".1473")


def test_equal_histograms_and_endpoint_states():
    # Gaussian dyadics. At most 16 in the denominator per sweep.
    s = t.src
    _, (a, b) = s.o.model(2)
    ident = np.eye(32, dtype=complex)
    p = [(ident - s.o.swaps(2)(j, j + 1)) / 2 for j in range(4)]
    f = b @ a
    y = -93 * ident
    for j, c in enumerate((-233, 474, 80, 96), 1):
        x = np.linalg.matrix_power(f, j)
        y += c * (x + x.conj().T) / 2
    assert sum(map(abs, (-93, -233, 474, 80, 96))) < 1000
    assert np.array_equal(f @ y @ f.conj().T, y)
    for phase, g in enumerate((a, b)):
        first, second = (0, 2) if phase == 0 else (3, 1)
        outer, inner = p[first], p[second]
        assert np.trace(y) == 0
        assert np.vdot(outer, y) == -501 and np.vdot(inner, y) == 501
        assert np.vdot(outer @ inner, y) == 0
        assert not np.einsum("ijkljm->iklm", y.reshape(2, 8, 2, 2, 8, 2)).any()
        # Measure Q from local q's before the active layer.
        total = 2 * (p[0] + p[3])
        for j in range(3):
            active = j + (j - phase) % 2
            turn = ident - (1 + 1j) * p[active]
            total += p[active] + 2 * turn.conj().T @ p[2 * j + 1 - active] @ turn
        assert np.vdot(total, y) == -2505
        for sign in (-1, 1):
            raw = 1000 * ident + sign * y
            assert np.vdot(outer @ inner, raw) == 2000
            assert np.vdot(outer + inner, raw) == 16000
            assert np.vdot(total, raw) == 104000 - 2505 * sign
        y = g @ y @ g.conj().T
