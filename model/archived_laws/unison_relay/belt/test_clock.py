"""Cross-check the transported clock and the complete conditional rate enclosures."""

import json
from math import log, pi
import numpy as np
import pytest
from flint import ctx, arb

from .. import trace
from ..echo.test_echo import compare
from . import clock, runs


@pytest.fixture(scope="module")
def readout():
    with ctx.workprec(128):
        return list(zip(runs.cases(), runs.load(), strict=True))


def test_record_and_rates(readout):
    with ctx.workprec(128):
        result = clock.analyse(readout, json.loads(runs.BOOK.read_bytes())["cases"])
    record = json.loads((runs.HERE / "clock.json").read_bytes())
    assert record.pop("receipt") == clock.packet.digest(runs.BOOK)
    compare(result, record)
    assert len(result["regular"]) == 32 and result["matched"] == 96
    assert len(result["thresholds"]) == 7
    for r in result["thresholds"]:
        assert r["upper"] - r["lower"] == 2**-16
        assert r["lower"] < r["nominal"] < r["upper"]
        assert len(r["rate_cover"]) >= 2
    for q in runs.POL:
        ((lo, hi),) = result["joint_rate"][str(q)]
        assert 0.999965 < lo < 1 < hi < 1.000009
    assert result["bias"] == 2 / 32 and result["log_vs_fitted_bias"] < 0
    assert result["log_vs"]["fair"] > log(100)
    for key in ("stop", "lose_one", "add_one"):
        assert result["log_vs"][key] < log(100)
    assert result["coupled_agreement"]["stop"] < 0.01
    assert min(result["coupled_agreement"][k] for k in ("lose_one", "add_one")) > 0.01
    assert result["relaxed"][0][0] < 0.996 and result["relaxed"][0][1] > 1.004


def test_independent_traversal(readout):
    # Run a separate predictor on whole sealed histories, including the noncentral
    # contact reconstruction. The score retains only the incoming hand at 11.
    count = 0
    for (_, n, q, s, g, _, _, j, step), (_, (i, t, h)) in readout:
        if not ((n in (1, 3, 29, 31, 63) and s == -1) or (n == -1 and step == 1)):
            continue
        _, rotations = clock.path(i, {k: t[k] for k in ("lo", "hi", "lab")}, g, q)
        p = clock.probability(rotations, j)
        reference = trace.probabilities((i, t, np.zeros_like(h)), j, origin=16)
        assert reference[g - 1, 11] == pytest.approx(p, abs=1e-11, rel=0)
        count += 1
    assert count == 22


def test_turn_intervention_and_aliases(readout):
    # Evaluate the direct transfer under alternative clocks even in the
    # disconnected branches found from each single gate.
    with ctx.workprec(128):
        records = []
        for (_, n, q, s, g, _, _, j, step), (_, (i, t, _)) in readout:
            if not (n == -1 and q == 0 and step == 1):
                continue
            p, rotations = clock.path(i, t, g, q)
            for rate in (0, 0.562823, 0.81255, 1.0, 1.352, 2.0):
                got = clock.probability(rotations, j, rate)
                expected = clock.profile(g, p, j, arb(rate))
                assert got == pytest.approx(float(expected), abs=1e-11, rel=0)
            records.append((g, p, j, rotations))
        assert len(records) == 3
        (g, p, j, default), (_, _, _, _), (_, _, _, quarter) = records
        assert g == 5 and j == 0
        np.testing.assert_allclose(default, quarter, atol=1e-12, rtol=0)
        assert abs(clock.probability(quarter, 1) - clock.probability(default, 0)) > 0.29
        # A phase offset is not a free time increment on both blocks.
        assert (
            abs(
                clock.probability(default, 1)
                - clock.probability(
                    default, 0, 1 - (pi / 2) / (4 * clock.LOW * clock.RHO)
                )
            )
            > 0.01
        )
        assert clock.cover([(g, p, j, -0.1, -0.05)]) == []
        r = 0.93
        value = float(clock.profile(g, p, j, arb(r)))
        bands = clock.cover([(g, p, j, value - 1e-7, value + 1e-7)])
        assert any(a <= r <= b for a, b in bands)
        assert all(not a <= 1 <= b for a, b in bands)
