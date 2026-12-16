"""Can a uniform principal-generator contribution repair a fixed face score?"""

import json
from fractions import Fraction as F
from pathlib import Path

from . import q_generator as gen
from . import q_weights as w

OUT = Path(__file__).with_suffix(".json")
SETTINGS = ("I", "II", "III", "IV", "V")
# A, B on each setting, then T on setting I.
POSITIVE = (2, -1, -4, -1, -2, 1, -3, 0, 6, 0, 3)
ZERO = (1, -1, -2, 0, 0, -2, 1, 3, 0, 0, 0)


def price(g, e):
    state = e, [F()] * len(g.area)
    rows = [e]
    for _ in range(3):
        assert all(d in g.index for d, v in state[0].items() if v)
        state = gen.q.fb.step(g, state)
        rows.append(state[0])
    gram = [
        [sum(v * y.get(d, 0) for d, v in x.items()) / 2 for y in rows] for x in rows
    ]
    powers = gen.moments(gram)
    assert powers[0] == 24
    return gen.enclose(powers)


def combine(coeff, rows):
    return tuple(
        sum(a * r[i if a >= 0 else 1 - i] for a, r in zip(coeff, rows, strict=True))
        for i in (0, 1)
    )


def report():
    p, h, s, ids = gen.q.apparatus()
    g = p.chart
    data = w.report()
    prices = {}
    faces = []
    log_rows = []
    for name in SETTINGS:
        block = data["settings"][name]
        assert block["total_in_chi"] == 24
        vals = block["Q1_times_18"]
        assert vals[0] == vals[3] and len(set(vals)) == 3
        prices[name] = [price(g, e) for e in w.fields(g, h, s, ids, name)]
        a, b, _ = zip(*block["contrasts"], strict=True)
        faces.extend([a, b])
        log_rows.extend(
            combine(c, prices[name]) for c in ((1, 0, 0, -1), (0, 1, -1, 0))
        )
    faces.append(tuple(row[2] for row in data["settings"]["I"]["contrasts"]))
    log_rows.append(gen.slope_bounds(dict(zip(gen.q.NAMES, prices["I"], strict=True))))
    results = {}
    for key, c in (("positive", POSITIVE), ("zero", ZERO)):
        residuals = [
            sum(x * y for x, y in zip(c, col, strict=True))
            for col in zip(*faces, strict=True)
        ]
        assert not any(residuals)
        results[key] = {
            "coefficients": c,
            "target_over_log2": c[-1],
            "log_over_chi": combine(c, log_rows),
            "abs_sum": sum(map(abs, c)),
        }
    return {
        "manifest": data["manifest"],
        "words": gen.q.NAMES,
        "log_prices_over_chi": prices,
        "certificates": results,
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, default=str) + "\n")
