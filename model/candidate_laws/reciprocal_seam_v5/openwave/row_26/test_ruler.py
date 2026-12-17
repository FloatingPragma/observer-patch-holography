"""Two conjugate launches impose incompatible requirements on one areal ruler."""

import json
from fractions import Fraction

from flint import arb, ctx

from . import ruler as r
from .test_arrival import check_rate


def test_shared_ruler():
    data = json.loads(r.OUT.read_bytes())
    assert data == r.run()
    n = data["attempts"]
    eps = Fraction(1, 200)
    with ctx.workprec(192):
        for key in ("guide", "fork"):
            rates = {}
            for sign, num in (("plus", 9), ("minus", 1)):
                alpha = Fraction(num, 10)
                sample = data[key][sign]
                assert abs(Fraction(sample["departures"], n) - alpha) < Fraction(1, 250)
                rows = sample["stations"]
                rates[sign] = [Fraction(x["clock"], n) for x in rows]
                indices = list(enumerate(rows, 1))
                if sign == "plus":
                    indices.append((6, data["further"][key]))
                for j, x in indices:
                    assert x["visits"] <= r.a.LIMIT
                    assert abs(Fraction(x["hits"], n) - alpha / j) < Fraction(1, 250)
                    assert abs(Fraction(x["transfer"], n) - (1 - alpha / j)) < Fraction(
                        1, 250
                    )
                    check_rate(n, (1 - arb(num) / (10 * j)) / 2, x["clock"])
                    direct = x["direct"]
                    assert direct["source_writes"] == direct["range"] == j
                    expected = 2 * alpha / 4**j
                    assert Fraction(direct["prompt_probability"]) == expected
                    count = direct["survivors"][-1]
                    assert count > 0 and abs(Fraction(count, n) - expected) < Fraction(
                        1, 250
                    )
            lower = ((rates["plus"][2] - eps) / (rates["plus"][1] + eps)) ** 2
            upper = ((rates["minus"][3] + eps) / (rates["minus"][0] - eps)) ** 2
            assert lower > Fraction(122, 100) > Fraction(112, 100) > upper
        # 18 clocks, 4 launches and 3 binary responses on each of 18 arms.
        assert 36 * arb(-12).exp() + 116 * (-2 * n * arb(".004") ** 2).exp() < arb(
            ".00025"
        )
