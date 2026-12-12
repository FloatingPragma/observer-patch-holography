"""Independent order-space evolution with a finite oscillator for a check."""

from fractions import Fraction as F
import json
import math
import numpy as np
import pytest
from scipy.linalg import expm
from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.broadcast.ledger import (
    balance as b,
)


def receipt():
    return json.loads((b.HERE / "readings.json").read_bytes())


def test_ledger():
    assert b.read.m.matches(b.HERE / "readings.json", b.run())


@pytest.mark.parametrize("n", [56, 80])
def test_displaced_oscillator(n):
    # One order-changing swap, dressed by its link and undone at the end.
    # Keep the splitter, forward and inverse odd words separate.
    i = np.eye(n)
    swap = np.kron([[0, 1], [1, 0]], i)
    split = (np.eye(2 * n) - 1j * swap) / np.sqrt(2)
    ladder = np.diag(np.sqrt(np.arange(1, n)), -1)
    for row in receipt()["cases"]:
        omega = row["omega"]
        lap = float(F(row["one_lap"]))
        alpha = math.sqrt(lap / omega)
        shift = expm(alpha * (ladder - ladder.T))
        word = np.block([[shift, i * 0], [i * 0, shift.T]])
        U = word.T @ split.conj().T @ word @ split
        home, arrived = np.split(U[:, :n], 2)
        number = np.arange(n)
        for trial in ("occupied", "blank"):
            d = row[trial]
            mu = d["input"] / omega
            initial = np.array(
                [math.exp(-mu) * mu**j / math.factorial(j) for j in range(n)]
            )
            for matrix, record in zip((home, arrived), d["branches"], strict=True):
                law = abs(matrix) ** 2 * initial[None, :]
                p = law.sum()
                before = (law.sum(axis=0) @ number) * omega / p
                after = (law.sum(axis=1) @ number) * omega / p
                np.testing.assert_allclose(
                    [p, before, after],
                    [
                        record["probability"],
                        record["conditional_input"],
                        record["retained_odd"],
                    ],
                    atol=1e-12,
                    rtol=0,
                )
        tail = (abs(home[9:, 0]) ** 2 + abs(arrived[9:, 0]) ** 2).sum()
        assert abs(tail - row["blank_odd_tail"]["probability"]) < 1e-13
        # The phase-locked preparation with X=−3 and its reverse.
        for sign, target in zip((1, -1), row["fixed_phase_odd_gain"], strict=True):
            beta = -sign * math.sqrt(row["occupied"]["input"] / omega)
            psi = expm(beta * (ladder - ladder.T))[:, 0]
            actual = (
                (abs(home @ psi) ** 2 + abs(arrived @ psi) ** 2 - abs(psi) ** 2)
                @ number
                * omega
            )
            assert abs(actual - target) < 1e-12


def test_pulse_work_and_compartment():
    pairs, patches, _ = b.read.m.source_data()
    for row in receipt()["cases"]:
        idx = next(i for i, p in enumerate(pairs) if p[:2] == row["face"])
        patch = patches[idx]
        a = np.array(patch["corners"]) / 6
        c = np.zeros((len(patch["taps"]), len(a) + 1))
        for i, (left, right) in enumerate(
            zip(patch["left"], patch["right"], strict=True)
        ):
            c[i, left] += 1
            c[i, right] -= 1
        c = c[:, :-1]
        u, v = c[:, 0] - c[:, 1], c[:, 0] + c[:, 1]
        support = {int(t[k]) for t in pairs[idx][8] for k in [0, 3]}
        outside = [
            i
            for i, t in enumerate(patch["taps"])
            if not support.intersection([t[0], t[3]])
            and min(patch["left"][i], patch["right"][i]) >= 0
        ]

        def mid(e):
            magnetic = -(c.T @ e) / (3 * a)
            return e + c @ magnetic / 6

        assert np.all(abs(mid(u)[outside]) < 1e-14)
        cost = (mid(3 * v)[outside] ** 2).sum() / (2 * b.K)
        np.testing.assert_allclose(
            cost, float(F(row["exterior_electric_per_pulse"])), atol=1e-15, rtol=0
        )
        # Change the allocation of magnetic squares, with identical seam
        # data. Only magnetic faces off the pair can change the internal sum.
        allocations = row["positive_allocations_after_one"]
        high, low = [allocations[t]["per_pulse"] for t in ("1/6", "1/12")]
        for parts in (high, low):
            assert sum(map(F, parts.values())) == F(row["common_pulse"])
        assert F(high["disjoint"]) == 2 * F(low["disjoint"])
        inside = [i for i, t in enumerate(patch["taps"]) if {t[0], t[3]} <= support]
        mag = -(c.T @ v) / a
        delta = abs(c[inside, 2:]).sum(axis=0) @ mag[2:] ** 2 / (24 * b.K)
        assert delta > 0
        np.testing.assert_allclose(
            delta, float(F(high["internal"]) - F(low["internal"])), atol=1e-15, rtol=0
        )
        p, q = row["occupied"], row["blank"]
        np.testing.assert_allclose(
            p["retained_odd"] - q["retained_odd"], p["input"], atol=1e-14, rtol=0
        )
        assert p["field_gain"] > q["field_gain"] > 0
        # A gate with all labels restored cannot have zero net field gain.
        assert p["field_gain"] > row["no_common_loop_gain"]
        assert p["field_gain"] < row["no_helper_gain"]
