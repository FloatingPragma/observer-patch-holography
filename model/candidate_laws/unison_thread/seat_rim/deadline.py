"""Stock of the two local questions on 295's clock, including every miss."""

from collections import Counter
import json
from math import exp, log

from ..seat_range import early
from . import read, replication


def kl(p, r):
    return p * log(p / r) + (1 - p) * log((1 - p) / (1 - r))


def report():
    panels = {}

    def table(rows):
        counts = Counter((h if h in read.EXTERIOR else None, int(y)) for h, y in rows)
        read.check(
            set(counts)
            == {(None, 0), (221, 0)}
            | {(h, y) for h in read.EXTERIOR[:3] for y in (0, 1)},
            "unverified support",
        )
        n = sum(counts.values())
        absent = counts[None, 0]
        marks = sum(counts[h, 1] for h in read.EXTERIOR)
        return dict(
            total=n,
            absent=absent,
            marks=marks,
            gate=n - absent,
            seats=[[h, counts[h, 0], counts[h, 1]] for h in read.EXTERIOR],
        )

    first = list(early.audit())
    panels["first"] = table((h, y) for _, setting, h, y, *_ in first if setting[0] < 2)
    panels["control"] = table(
        (h, y) for _, setting, h, y, *_ in first if setting[0] == 2
    )
    panels["repeat"] = table(
        (t["seat"], t["mark"]) for t in replication.report()["trials"]
    )
    c = kl(1 / 4, 3 / 7)
    return dict(
        panels=panels,
        required=3 / 7,
        upper=1 / 4,
        conditional_gap=c,
        global_gap=-log((1 + 7 * exp(-c)) / 8),
        reference_gaps=[kl(q, 7 / 8) + q * c for q in (0.75, 0.95)],
        slope_lower=log(4) - log(4 / 3) / 4,
        slope_upper=log(4),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
