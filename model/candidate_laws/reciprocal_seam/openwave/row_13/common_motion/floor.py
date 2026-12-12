"""An endpoint work bound when the exchange signal is slightly imperfect."""

from fractions import Fraction as F
import json
from pathlib import Path
from ..neutral_floor import check_positive as positive
from ..neutral_floor import verify as neutral
from ..charged_floor import measure as charged

HERE = Path(__file__).resolve().parent
D = F(1, 10**6)
L = 1100
CAP = F(607, 1000)
BUDGET = F(1, 150)
UNIT = 10**12


def down(t):
    return int(t * UNIT // 1)


def up(t):
    return -down(-t)


def bounds(g, meter):
    r, d = neutral.resistances(g)
    assert max(map(max, r)) < 6 * d
    record = json.loads((HERE.parent / "neutral_floor/readings.json").read_bytes())[
        "equal"
    ]
    least = F(record["minimum_work"])
    # Recheck the earlier neutral result against a different grounding.
    neutral.verify(g, r, d, record, True)
    terms, rows = positive.verify(g, r, d, CAP)
    q = charged.template()
    best = CAP * (1 - F(12, L))
    split = []
    for mean, t, connected in rows:
        assert charged.exact(t, q, meter) == mean <= CAP
        if connected:
            continue
        values = [charged.exact(t, v[None, :], meter) for v in q]
        assert min(values) > 0 and sum(values) == mean * 81
        var = sum((v - mean) ** 2 for v in values) / 81
        reduced = mean - var / L
        best = min(best, reduced)
        split.append(
            dict(
                sites=t, mean=down(mean), variance_upper=up(var), adjusted=down(reduced)
            )
        )
    assert len(rows) == 16 and len(split) == 7
    assert best > F(600235, 10**6)

    def finish(b):
        return down(b * (1 - D / 3) - L * D / 3)

    return dict(
        penalty=L,
        deficit=up(D),
        cap=down(CAP),
        candidates=terms,
        complete=len(rows),
        splits=split,
        neutral=finish(least * (1 - F(12, L))),
        positive=finish(best),
    )
