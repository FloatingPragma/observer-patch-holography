"""Which observer comparison is full on a fixed opening histogram?"""

from collections import Counter, defaultdict
from fractions import Fraction as Q
import json
from math import log
from pathlib import Path

import numpy as np

from ....unison_reply import packet
from ..refinement import read
from . import radial, reservoir, seats

OUT = Path(__file__).with_suffix(".json")


def readouts(i, t, h, slot):
    w = read.words(i)[0]
    c, d = map(int, w[[37, 8], 0])
    pos = tuple(k for k in reservoir.POSITIONS[1:] if w[k, 0] // 27 == 1)
    if len(pos) > 1:
        raise ValueError("reservoir")
    signs = tuple(int(t["lo"][0, e] > t["hi"][0, e]) for e in seats.EDGES)
    # Every bit can be read outside 8. The final bit is shared with 8.
    edges = slot[8, t["lab"][0, 8]]
    assert edges[0] == 61
    ext = c, pos, signs
    local = (
        tuple(w[8]),
        int(h[0, 8]),
        tuple(t["lab"][0, 8]),
        tuple(t["view"][0, 8]),
        *(tuple(t[k][0, edges]) for k in ("lo", "hi", "close")),
        tuple(t["rate"][0, i["faces"][8]].ravel()),
    )
    return (pos or (9,))[0], dict(
        endpoints=(d, c),
        with_position=(d, (c, pos)),
        with_offers=(d, ext),
        local_offer=((d, signs[-1]), ext),
        local_write=(local, ext),
    )


def analyze(rows):
    by_site = defaultdict(Counter)
    inside = Counter()
    for site, x, y in rows:
        by_site[site][x] += 1
        inside[x] += 1
    if set(by_site) != set(reservoir.POSITIONS) or any(
        c.total() != 8 for c in by_site.values()
    ):
        raise ValueError("not all five classes equally represented")
    pairs = {(x, y) for _, x, y in rows}
    counts = Counter(x for x, y in pairs)
    n = len(rows)
    z = len(pairs)
    p = {x: Q(m, n) for x, m in inside.items()}

    def slope(dest):
        # Unit probability transfer from single at 9 to single at dest.
        dp = {x: Q(by_site[dest][x] - by_site[9][x], 8) for x in p}
        ds = -sum(dp[x] * log(p[x]) for x in p)
        dk = sum(dp[x] * log(counts[x]) for x in p)
        return dict(entropy=ds, capacity=dk, residual=ds + dk)

    changes = [slope(dest) for dest in reservoir.POSITIONS[1:]]
    return dict(
        distinct_joint=z,
        inside_sizes=sorted(inside.values(), reverse=True),
        multiplicities=sorted(counts.values(), reverse=True),
        saturated=all(p[x] == Q(counts[x], z) for x in p),
        slopes=changes,
        mean_entropy_slope=sum(c["entropy"] for c in changes) / 4,
    )


def report():
    records = dict(reservoir.load())
    info = records[reservoir.ARMS[0]][0]
    slot, models = radial.frames(info)
    rows = defaultdict(list)
    for i, t, h in records.values():
        site, panels = readouts(i, t, h, slot)
        for k, (x, y) in panels.items():
            rows[k].append((site, x, y))
    times = radial.fit(
        {str(k): v for k, v in records.items()}, slot, {"patch": models["patch"]}
    )
    first = [t["rate"][0] for _, t, _ in list(records.values())[:8]]
    for (_, t, _), original in zip(records.values(), first * 5, strict=True):
        np.testing.assert_array_equal(t["rate"][0], original)
    return dict(
        receipt=packet.digest(reservoir.BOOK),
        writes=times["writes"],
        timing=times["summary"]["patch"],
        destinations=list(reservoir.POSITIONS[1:]),
        first_loop_equal=32,
        panels={k: analyze(v) for k, v in rows.items()},
    )


if __name__ == "__main__":
    data = report()
    print(data["timing"])
    for k, v in data["panels"].items():
        print(
            k,
            v["multiplicities"],
            v["mean_entropy_slope"],
            [r["entropy"] for r in v["slopes"]],
        )
    OUT.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
