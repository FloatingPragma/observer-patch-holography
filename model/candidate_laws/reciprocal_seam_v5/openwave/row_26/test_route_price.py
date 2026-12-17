"""Check the instruments and every price on the extended routes."""

import json
from collections import Counter

import numpy as np

from ...research.holography.common.settled.scatter.test_radii import trace
from . import route_price as r


def test_both_balances():
    appointment_counts = []
    for name in r.INSERT:
        ref, old, _ = trace(r.src.radii.BALANCED[name])
        assert np.array_equal(old, [17, 17, 5])
        for role, target in (("travel", [19, 19, 19]), ("inclusive", [17, 17, 19])):
            seq = r.schedule(name, role)
            appointment_counts.append(Counter(seq))
            v, price, _ = trace(seq)
            assert np.array_equal(v, ref)
            assert np.array_equal(price, target)
            extra = trace(seq + [0, 2, 4, 6])[1] - price
            assert np.array_equal(extra, [2, 2, 0])
            # Compare each local sign probability with the independent
            # increment of the total exchange price, before its visit.
            for n, k, probs in r.programs(name, role):
                prefix = seq[: n - 1]
                if n == 84:
                    prefix = prefix + [0, 2]
                increment = trace(prefix + [k])[1] - trace(prefix)[1]
                assert np.array_equal(increment, 2 * probs[:, 2])
    assert all(v == appointment_counts[0] for v in appointment_counts)


def test_replay():
    result = json.loads(r.OUT.read_bytes())
    assert json.loads(json.dumps(r.run())) == result
    assert (
        result["manifest"]
        == "e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a"
    )
    assert result["offers"] == 4 * 86 * 3 * r.N
    half = result["price_half_width"]
    assert half < 0.031
    for row in result["experiments"].values():
        for role, exp in row.items():
            prices = {
                "travel": np.array([19, 19, 19] if role == "travel" else [17, 17, 19]),
                "interval": np.array([2, 2, 0]),
            }
            prices["inclusive"] = prices["travel"] + prices["interval"]
            assert len(exp["readings"]) == 86
            assert all(
                sum(bank) == r.N for _, _, data in exp["readings"] for bank in data
            )
            for k, value in prices.items():
                assert max(abs(exp[k]["price"] - value)) < half
                assert abs(exp[k]["slope"] - (value[0] - value[2])) < 2 * half
