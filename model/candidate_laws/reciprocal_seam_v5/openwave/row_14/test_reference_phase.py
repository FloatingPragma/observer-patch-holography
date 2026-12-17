"""Active pair phases survive comparison. A common exposure to all stocks does not."""

import json
from cmath import exp, phase

import numpy as np
from flint import arb, ctx
from scipy.linalg import expm
from sympy import Matrix

from . import reference_phase as p


def test_replay_and_held_charge():
    data = json.loads(p.OUT.read_bytes())
    replay = p.report()
    for row, original in zip(replay["cases"], data["cases"], strict=True):
        for key in ("right_only", "both", "plate"):
            np.testing.assert_allclose(row[key], original[key], atol=1, rtol=0)
        assert row["totals"] == original["totals"] and row["word"] == original["word"]
    np.testing.assert_allclose(
        replay.pop("sharp_strict"), data["sharp_strict"], atol=1, rtol=0
    )
    del replay["cases"]
    assert replay == {key: data[key] for key in replay}
    g, chi, _ = p.r.predict(*(x / p.UNIT for x in data["sharp_strict"]))
    for arm in ("both", "plate"):
        measured = []
        for row in data["cases"]:
            c, _, b = row["word"]
            left, right = row["totals"]
            r = p.fringe(row["right_only"])
            t = p.fringe(row[arm])
            assert abs(r) > 0.49 and abs(t) > 0.25
            for v in (4, b):
                assert abs(p.stay(c, v, -p.Q[b], g, chi)) > 0.70
            ratio = t / r / p.forecast(c, b, g, chi)
            price = 0.02 if arm == "plate" else 0
            assert abs(ratio - exp(1j * price * (left - right))) < 1e-8
            measured.append(ratio)
        held = measured[0] * measured[3] / measured[1]
        assert abs(phase(measured[5] / held)) < 1e-8
        # An arm-specific phase drift can fail the held comparison.
        assert abs(phase(measured[5] * exp(0.01j) / held)) > 4 * 0.00062


def test_rank_and_active_fee():
    charges = (-6, -3, -2, 0, 1, 2)
    rows = []
    for c, b in p.CASES:
        u, v = p.Q[c], p.Q[c] + p.Q[b]
        rows.append([int(x == u) - int(x == v) for x in charges])
        assert abs(p.fringe(p.counts(c, b, True, mark=True))) < 1e-12
        for active in (False, True):
            reference = p.fringe(p.counts(c, b, active))
            offset = exp(0.43j)
            assert (
                abs(p.fringe(p.counts(c, b, active, offset)) - offset * reference)
                < 2e-9
            )
        # Direct synthetic payments during both active turns.
        # Sorted owner slots are 8,7,9. The path order is 7,8,9.
        edges = ((1, 0), (0, 2))
        sector = p.r.v.Sector(edges, {0: 4, 1: c, 2: b}, [-p.Q[b]] * 2)
        parked = -p.Q[c] - p.Q[b]
        unitary = np.eye(len(sector.words), dtype=complex)
        for k, (i, j) in enumerate(edges):
            q = np.array([[p.Q[x] for x in w] for w in sector.words])
            assert np.all(parked + q.sum(axis=1) == 0)
            fee = np.diag(0.02 * (q[:, i] + q[:, j]))
            unitary = expm(-1j * (sector._generator((k,)) + fee)) @ unitary
        y = sector.words.index((b, c, 4))
        predicted = [abs(unitary[0, 0] + z * unitary[0, y]) ** 2 / 2 for z in p.PHASES]
        np.testing.assert_allclose(
            predicted,
            np.array(p.counts(c, b, True, exp(-0.02j * p.Q[b]))) / p.UNIT,
            atol=1e-9,
            rtol=0,
        )
    # Delete a common reference. Determinant one also works modulo whole turns.
    assert abs(Matrix(rows[:5])[:, 1:].det()) == 1
    assert Matrix(rows[5]) == Matrix(rows[0]) - Matrix(rows[1]) + Matrix(rows[3])


def test_phase_errors():
    data = json.loads(p.OUT.read_bytes())
    g, chi, _ = p.r.predict(*(x / p.UNIT for x in data["sharp_strict"]))
    with ctx.workprec(128):
        prob, strict = (arb(n, 10000) / p.UNIT for n in data["sharp_strict"])
        z = (strict - arb(1) / 2) / prob
        norm = (1 + z**2).sqrt()
        angle = (prob.sqrt() * norm).asin() / norm
        dg, dc = arb(".000013"), arb(".000004")
        assert abs(angle - g) < dg and abs(2 * angle * z / 9 - chi) < dc
        # Error on two separate retention amplitudes plus one inactive cut.
        prediction = 2 * ((2 * dg + 36 * dc) / arb(".70")).asin() + 9 * dc
        observed = sum(
            ((arb(2).sqrt() / 100000) / arb(m)).asin() for m in (".49", ".25")
        )
        assert prediction + observed + arb("1e-7") < arb(".00062")
