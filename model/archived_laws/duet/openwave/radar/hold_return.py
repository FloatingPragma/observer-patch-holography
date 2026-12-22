"""Secondary comparison of two signed receipts, after scoring home 8."""

from collections import Counter
import gzip
from hashlib import sha256
import json
from math import comb, pi, sin, sqrt

import numpy as np

from . import displaced as d


def verify():
    raw = gzip.decompress(d.ARCHIVE.read_bytes())
    assert sha256(raw).hexdigest() == d.DIGEST
    frame = d.opening()
    turns = {}
    for i, edge in enumerate(frame.mesh.pair):
        if 3 not in edge:
            continue
        for bit in (0, 1):
            sign = (1 - 2 * bit) * (1 if edge[1] == 3 else -1)
            turns[i, bit] = d.law.pulse(int(frame.mesh.port[i]), sign * pi / 6)[3:, 3:]
    cross = d.event(frame, (3, 8), 0).index
    cases = Counter()
    misses = Counter()
    total = lost = 0
    expectation = variance = 0.0
    for rows in json.loads(raw):
        n = next(j for j, row in enumerate(rows) if d.OUT[row[4]] == "strict")
        if (
            rows[n][-2] != 4
            or rows[-1][:3] != [0, cross, 1]
            or d.OUT[rows[-1][4]] != "odd"
        ):
            continue
        # First compute the incoming forecast. Opening work and terminal
        # phase have no role in the path product.
        v = np.array([0.0, 1.0], complex)
        holds = outside = 0
        for kind, i, bit, _, outcome, *_ in rows[n + 1 : -1]:
            if (
                d.KINDS[kind] != "load"
                or (i, bit) not in turns
                or d.OUT[outcome] not in ("odd", "quiet")
            ):
                continue
            if i == cross:
                assert bit == 0 and d.OUT[outcome] == "odd"
                holds += 1
            else:
                assert d.OUT[outcome] == "quiet"
                outside += 1
            v = turns[i, bit] @ v
        p = abs((turns[cross, 1] @ v)[0]) ** 2
        miss = int(rows[-1][-1] != 4)
        if not outside:
            target = (1 + 1 / sqrt(5)) * sin((holds - 1) * pi / 12) ** 2 / 2
            assert abs(p - target) < 1e-12
            cases[holds] += 1
            misses[holds] += miss
        total += 1
        lost += miss
        expectation += p
        variance += p * (1 - p)
    n = sum(cases.values())
    m = sum(misses.values())
    assert misses[1] == 0 and cases[1] > 0 and m > 0
    return dict(
        tagged=total,
        misses=lost,
        expected=float(expectation),
        sd=float(sqrt(variance)),
        direct=n,
        direct_misses=m,
        by_holds={k: [misses[k], cases[k]] for k in sorted(cases)},
        constant_tail=comb(n - cases[1], m) / comb(n, m),
    )


if __name__ == "__main__":
    print(json.dumps(verify()))
