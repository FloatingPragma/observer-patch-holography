"""Integrate actual timed translations in two independent oscillator cutoffs."""

from fractions import Fraction as Q
import json
import math

import numpy as np
import pytest
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.broadcast.cooling import (
    energy as e,
)


def test_ball_comparison():
    assert e.send.m.matches(e.HERE / "readings.json", e.run())


@pytest.mark.parametrize("size", [24, 40])
def test_four_writes(size):
    levels = np.arange(size)
    ladder = np.diag(np.sqrt(levels[1:]), -1)
    X = np.array([[0, 1], [1, 0]])
    Y = np.array([[0, -1j], [1j, 0]])
    for row in json.loads((e.HERE / "readings.json").read_bytes())["cases"]:
        lam = row["lam"]
        theta = math.acos(1 - lam / 18)
        omega = 3 * math.sin(theta)
        alpha = math.sqrt(lam / (18 * omega))
        turns = (*row["first_pair"], *row["second_pair"])
        for name, flip in (("blank", 1), ("occupied", 1), ("reverse", -1)):
            # Schrödinger frame. All four writes use the same quadrature.
            U = np.eye(2 * size, dtype=complex)[:, :size]
            age = 0
            for axis, t in zip((X, -X, -flip * Y, flip * Y), turns, strict=True):
                U *= np.tile(np.exp(-1j * (t - age) * theta * levels), 2)[:, None]
                U = expm(np.kron(axis, alpha * (ladder - ladder.T))) @ U
                age = t
            mu = 0 if name == "blank" else float(Q(row["energy"])) / omega
            pop = np.array(
                [math.exp(-mu) * mu**j / math.factorial(j) for j in range(size)]
            )
            out = (abs(U) ** 2 @ pop).reshape(2, size)
            p = out[1].sum()
            delta = omega * ((out.sum(axis=0) - pop) @ levels)
            ref = row[name]
            np.testing.assert_allclose(
                [p, delta],
                [float(ref["flip"]), float(ref["confined_gain"])],
                rtol=0,
                atol=1e-14,
            )


def test_same_receivers():
    c = e.run()
    for row, (d, p, C, f, g, listeners, arms) in zip(
        c["cases"], e.link.panels(), strict=True
    ):
        pulse = [i // 3 for i in arms[0]]
        assert all(3 * x == y for x, y in zip(pulse, arms[0], strict=True))
        E = e.send.step(p, pulse)
        (idx,) = [i for i, t in enumerate(p["taps"]) if t[:6] == row["receiver"]]
        assert E[idx] == Q(row["electric"])
        z = row["pilot_comparison"]
        assert e.link.magnetic(C, g, pulse, E) == Q(z["magnetic"])
        assert listeners == z["receivers"]
        assert row["faces"] == d["face"]
        assert sum(i * i for i in pulse) == 36 * Q(row["work"])
