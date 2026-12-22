"""Check the bank without a stop or tag and verify the independent frequency comparison."""

from copy import deepcopy
import gzip
from hashlib import sha256
import json
from math import asin, cos, exp, pi, sin, sqrt

import numpy as np
import pytest

from . import meter, read, release, weigh


def journal():
    return json.loads(gzip.decompress((release.BASE / "meter.json.gz").read_bytes()))


def test_receipts_and_hidden_readings():
    saved = json.loads((release.BASE / "weigh.json").read_bytes())
    raw = gzip.decompress((release.BASE / "meter.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == saved["sha256"]
    result = weigh.evaluate(json.loads(raw))
    result["sha256"] = saved["sha256"]
    read.compare(json.loads(json.dumps(result)), saved)
    assert sum(1 for _ in result["panels"]) == 18
    assert len(result["residuals"]) == 6
    for d, split, mode, prep, counts, rows in journal():
        assert len(rows) == 4096 and len(counts) == 18
        # The inverse receives no path, sign, clock or lottery record.
        after = weigh.balance_only([r[4] for r in rows])
        assert after["paid"] == sum(r[-1] is not None for r in rows)
    first = deepcopy(rows[0])
    first[4] = [0, 0] if first[1] else [-1, 1]
    with pytest.raises(AssertionError):
        weigh.audit(prep, d, [first])


def test_native_start_and_ordinary_spending():
    for d in (0, 2, 16):
        sim, posts, prep = meter.opening(d)
        assert np.all(posts == d)
        assert (sim.electric**2).sum() == (10 if d else 0)
        q = sim.reserve2.copy()
        probs, _ = meter.signals(posts, 8, 1)
        rng = np.random.default_rng(42)
        rows = [meter.cycle(sim, probs, rng) for _ in range(32)]
        assert {rec[1] for rec in rows} == {0, 1}
        assert weigh.audit(prep, d, rows)["transfers"] > 0
        np.testing.assert_array_equal(q, sim.reserve2)


def test_frequency_and_payment_without_using_the_forward_eigenvectors():
    # The first nonconstant adjacency band has eigenvalue sqrt(5)/3.
    mat = np.zeros((20, 20))
    mat[np.arange(20)[:, None], np.array(release.layout()[0])] = 1 / 3
    np.testing.assert_allclose(
        np.linalg.eigvalsh(mat)[-2], sqrt(5) / 3, atol=2e-15, rtol=0
    )
    for mode, level in enumerate((1, sqrt(5) / 3)):
        for split in (0, 4, 8):
            d = 2

            def angle(q):
                return asin(exp((3 + sqrt(5) - q) / 64))

            rate = exp(-d / 32)
            difference = angle(14 - split) - angle(14 + split)
            value = rate * (
                sin(difference / 2) ** 2 + (1 - level) * sin(angle(14)) ** 2 / 2
            )
            nu = 32 * asin(sqrt(value) / 16)
            observed, clock = meter.signals(np.full(20, d), split, mode)
            np.testing.assert_allclose(
                clock, [(1 + cos(nu * t)) / 2 for t in meter.DELAYS], rtol=0, atol=3e-10
            )
            paid = sum(sum(p[20:]) * 2 / (4 * k * k - 1) for k, p in observed.items())
            assert -1e-10 <= pi / 4 * sin(nu) - paid < 1 / 513 + 1e-10


def test_lottery_tail_and_balance_bounds():
    k = np.arange(1, 257)
    np.testing.assert_allclose(
        (2 / (4 * k * k - 1)).sum() + 1 / 513, 1, rtol=0, atol=1e-15
    )
    assert weigh.cash_interval(0)[1][0] == 0
    assert weigh.subtract((0, 0.1), (0, 0.2))[0] == 0
    assert weigh.clock_interval([65536] * 18)[0] == 0
    with pytest.raises(ValueError):
        weigh.subtract((0, 0.1), (0.2, 0.3))
    # A credit without a matching debit is never a payment observation.
    with pytest.raises(AssertionError):
        weigh.balance_only([[0, 1]] * 4096)
