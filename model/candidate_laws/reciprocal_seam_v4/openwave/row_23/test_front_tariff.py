"""Independent local charge gradients and finite rate errors."""

import json
from math import pi

from flint import arb, ctx
import numpy as np
import pytest

from . import front_tariff as t

DATA = json.loads(t.OUT.read_bytes())


def test_native_replay_and_controls():
    for name, row in t.report().items():
        expected = DATA[name]
        for key, value in expected.items():
            if key == "rows":
                value = np.vstack(value)
                fresh = np.vstack(row[key])
            else:
                fresh = row[key]
            np.testing.assert_allclose(fresh, value, atol=2e-10, rtol=0)
        for k, checks in enumerate(row["rows"]):
            prices, exchange = t.decode(checks)
            np.testing.assert_allclose(exchange, pi / 4, atol=1e-10, rtol=0)
            if name == "native":
                # Y crosses 1→4 or 0→3. X crosses 3→4 or 0→1.
                # At the encounter the joint exchange crosses 0→4.
                assert 108 * prices == pytest.approx(
                    [15, 9, 7, 1] if k < 3 else [15, 16, 7], abs=1e-8
                )
        assert min(np.vstack(row["rows"])[:, 0]) > 0.0077
        gap = t.flight.recover([row["terminal"][0]], [row["terminal"][1]])[0] - np.dot(
            t.WEIGHTS, row["prices"]
        )
        assert gap == pytest.approx(
            dict(active=-6 / 216, idle=1 / 216).get(name, 0), abs=2e-10
        )
    assert DATA["active"]["measured"] == DATA["idle"]["measured"]
    assert DATA["active"]["terminal"] != DATA["idle"]["terminal"]
    assert DATA["opposed"] == DATA["native"]


def test_accuracy_per_unconditional_rate():
    def price_check(row):
        mask, hit, odd = [arb(str(a), "1e-7") for a in row]
        detuning = (mask - 2 * odd) / hit
        factor = (1 + detuning**2 / 4).sqrt()
        exchange = ((hit / mask).sqrt() * factor).asin() / factor
        return exchange * detuning, exchange

    with ctx.workprec(100):
        for name, rec in DATA.items():
            prices = [0] * 7
            for j, rows in enumerate(rec["rows"]):
                costs, turns = zip(*(price_check(x) for x in rows), strict=True)
                if j == 3:
                    prices[j] = (costs[0] + costs[2] - costs[1]) / 6
                else:
                    prices[j] = (costs[0] - costs[1]) / 6
                    prices[6 - j] = (costs[2] - costs[3]) / 6
            assert all(
                abs(p - arb(str(x))) < 0.0001
                for p, x in zip(prices, rec["prices"], strict=True)
            )
            exposure = sum(a * b for a, b in zip(prices, t.WEIGHTS, strict=True))
            centre = arb("25.0") / 108 + (arb(7) / 216 if name == "active" else 0)
            assert abs(exposure - centre) < 0.001
            assert abs(turns[1] - arb.pi() / 4) < 0.0001
            for counts in rec["terminal"]:
                assert min(abs(t.flight.fringes(counts))) > 0.00096
