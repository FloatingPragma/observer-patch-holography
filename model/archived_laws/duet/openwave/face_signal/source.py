"""Infer one signed current pulse from reserve credits, hiding outgoing flux."""

from collections import Counter
from fractions import Fraction as F
import json
from pathlib import Path
import sys

from model.candidate_laws.duet.receipts import same
from . import archive

OUT = Path(__file__).with_suffix(".json")


def fit(a, b):
    """Unit-star response x, work conversion g. Credit g(2 r x - 5 x²)."""
    r0, r1 = abs(a["before"]), abs(b["before"])
    assert r0 != r1
    slope = F(a["credit"] - b["credit"], r0 - r1)
    loss = r0 * slope - a["credit"]
    assert slope > 0 and loss > 0
    x = 2 * loss / (5 * slope)
    return x, slope / (2 * x)


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    # Use the same archive but with only the first two price pairs exposed.
    paid = json.loads(archive.OUT.read_text())["paid"]

    def bill(r):
        return {k: r[k] for k in ("before", "credit")}

    x, g = fit(*map(bill, paid[:2]))
    calibration = list(map(bill, paid[:2]))
    tally = Counter()
    for r in paid:
        q = r["before"]
        s = 1 if q > 0 else -1
        assert r["after"] == q - 5 * s * x
        assert r["credit"] == g * (2 * abs(q) * x - 5 * x * x)
        tally[abs(q)] += 1
    # An amplitude chosen to give the correct bill is not identified
    # by one observation. Reflect about the maximum of the work parabola.
    other = F(2 * abs(paid[0]["before"]), 5) - x

    def rival(r):
        return g * (2 * abs(r["before"]) * other - 5 * other * other)

    assert rival(paid[0]) == paid[0]["credit"] and rival(paid[1]) != paid[1]["credit"]
    local = []
    for f in range(12):
        by_magnitude = {abs(r["before"]): bill(r) for r in paid if r["face"] == f}
        if len(by_magnitude) >= 2:
            assert fit(*list(by_magnitude.values())[:2]) == (x, g)
            local.append(f)
    return dict(
        calibration=calibration,
        amplitude=str(x),
        conversion=str(g),
        rival=str(other),
        rival_second_credit=str(rival(paid[1])),
        held_out_bills=len(paid) - 2,
        held_out_sums=len(paid),
        magnitudes={str(k): v for k, v in sorted(tally.items())},
        separate_fits=local,
    )


def verify():
    data = collect()
    assert same(data, json.loads(OUT.read_text()))
    return data


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        result = collect()
        OUT.write_text(json.dumps(result, indent=2) + "\n")
    else:
        result = verify()
    print(result)
