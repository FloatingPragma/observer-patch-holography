"""Test a common conversion from whole modular flow to a two-visit clock."""

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import branch_bounds as b

OUT = Path(__file__).with_suffix(".json")
ERR = F(11, 10**6)
UNIT = 10**9


def swaps(data):
    """Upper bounds on squared matrix elements using the ten isolated lines."""
    s = np.eye(10, dtype=int) - b.operators()[4].astype(int)
    assert np.array_equal(s @ s, np.eye(10))
    columns = [np.array(row["v"], dtype=object).T for row in data["witness"]]
    norms = [x @ x + y @ y for x, y in columns]
    upper = []
    for i, (x, y) in enumerate(columns):
        row = []
        for j, (a, c) in enumerate(columns):
            re, im = x @ s @ a + y @ s @ c, x @ s @ c - y @ s @ a
            square = F(re**2 + im**2, norms[i] * norms[j])
            # Vary each of two rank-one projections by < 1e-10 in trace distance.
            row.append(min(F(1), square + F(2, 10**10)))
        upper.append(row)
    return upper


def lower(t, p, d, upper):
    """Bound 1 minus the sign correlation using squared log gaps."""
    loss = F(0)
    for i, row in enumerate(upper):
        for j, a in enumerate(row):
            if i == j:
                continue
            r = max(
                (p[u] + ERR) * d[v] / ((p[v] - ERR) * d[u]) for u, v in [(i, j), (j, i)]
            )
            assert r >= 1
            z = t * t * (r - 1) ** 2 / r
            loss += (p[i] + ERR) * a * min(2, z / 2 - z**2 / 24 + z**3 / 720)
    return 1 - loss


def read():
    data = b.read()
    paths = [
        OUT.with_name(k + ".json")
        for k in ("boundary_signals", "cost_history", "branch_bounds")
    ]
    signed, sign = (json.loads(path.read_bytes()) for path in paths[:2])
    d = data["ranks"]
    assert d == signed["d"]
    p = [F(n, signed["scale"]) for n in signed["readings"]["reference"]["weights"]]
    assert min(p) > ERR
    upper = swaps(data)
    # The diameter is at least log of the per-outcome ratio for lines 6 and 4.
    ratio = (p[6] - ERR) * d[4] / ((p[4] + ERR) * d[6])
    assert ratio > 45 > (1 - F("3.8") / 4096) ** -4096
    assert F(44, 7) < F("3.8") * F("1.66")
    assert F(88, 7) < F("3.8") * F("3.31")
    rates = sign["trials"]["reference"]["rates"]
    assert sign["tests"][3] == [2, 3]
    observed = 1 - 2 * F(rates[1] - rates[6] + rates[7], sign["scale"])
    assert F(".48205") < observed < F(".48206")
    bounds = {t: int(lower(F(t), p, d, upper) * UNIT) for t in ["1.66", "3.31", "3.9"]}
    assert bounds["3.9"] > 49 * UNIT // 100
    return dict(
        inputs={path.name: sha256(path.read_bytes()).hexdigest() for path in paths},
        measurement="481 and 483, sign product at 0 and 2",
        line_error=str(ERR),
        unit=UNIT,
        measured=round(observed * UNIT),
        lower_at_most_rate=bounds,
        proper_time=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
