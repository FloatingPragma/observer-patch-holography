from copy import deepcopy

import numpy as np
import pytest

from . import run, reader, check


def test_reciprocal_rates_and_destination_controls():
    rows = check.records()
    result = check.verify(rows)
    assert result["misses"] == [0, 108, 176]
    assert result["bills"] == [0, 8, 32] * 2
    assert min(lo for lo, _ in result["returns"][:3]) > 0.544
    assert max(hi for _, hi in result["returns"][3:]) < 0.494
    for i, row in enumerate(rows):
        assert len(row["history"]) == 20
        assert all(
            len(entry["strict"]) == 10 and len(entry["spare"]) == 16 * (i // 3)
            for entry in row["history"]
        )


def test_opening_and_independent_recurrence():
    rng = np.random.default_rng(42)
    graph = run.layout()[0]
    for moved in (0, 1):
        for w in (0, 8, 32):
            sim, _ = run.opening(rng, 5, w, moved)
            rates = np.full(20, reader.P * np.exp(-2 / 64))
            rates[13 if moved else 0] *= np.exp(-0.25)
            steps = [1, 2, *run.LATE]
            prob = run.release(sim, 5, steps)
            expected = reader.field(rates, w, graph, run.PARTNER, steps)
            np.testing.assert_allclose(
                [prob[n].reshape(20, 5).sum(axis=1) for n in steps],
                expected,
                rtol=0,
                atol=2e-13,
            )
            for i, j in run.PARTNER.items():
                p = run.release(sim, i, [1])[1].reshape(20, 5)
                a = rates[i] ** 2 * rates[j] / (rates[i] + rates[j]) / 3
                assert p[j, graph[j].index(i)] == pytest.approx(
                    (1 - 2 * a) ** 2, abs=1e-14
                )
                assert p[i, 4] == pytest.approx(
                    4 * a * (rates[i] * w / 128) ** 2, abs=1e-14
                )


def test_withheld_corruptions_fail():
    rows = check.records()
    bad = deepcopy(rows)
    bad[0]["books"][0]["faces"] = {}
    with pytest.raises(ValueError):
        check.verify(bad)
    rows[0]["books"][0]["early"][1][0] += 1
    with pytest.raises(ValueError):
        check.verify(rows)
