"""Infer the contact order from single next-name counts.

This reader takes only the name at launch and the four counts plus
abstentions. It receives no event times, detector spacing or registration.
Use exact integers for every comparison with an alternative.
"""

import json
from fractions import Fraction as F
from itertools import combinations_with_replacement, pairwise, product
from math import exp

from .registration import HERE, digest

SOURCE = HERE / "return_words.json"
END = "AFEG"
EXTRA = 3
EPS = F(1, 500)
LOOSE = F(1, 400)
HORIZON = 40


def candidates(extra=EXTRA):
    """All trivalent trees on the four named leaves with up to extra subdivisions.

    The order of the two outer edges followed by the trunk specifies
    a cyclic order at each fork. Moving a cut in the cyclic order
    changes individual clock origins but no closed count.
    """
    for mate in END[1:]:
        pair = "A" + mate
        other = "".join(k for k in END if k not in pair)
        for n in range(extra + 1):
            for insert in combinations_with_replacement(END + "|", n):
                for x, y in product((1, -1), repeat=2):
                    order = pair[::x] + other[::y]
                    b = []
                    for leg in order + "|":
                        left, right = (
                            ("U", "V")
                            if leg == "|"
                            else (leg, "U" if leg in pair else "V")
                        )
                        path = (
                            [left]
                            + [leg + str(q) for q in range(insert.count(leg))]
                            + [right]
                        )
                        b.extend(pairwise(path))
                    yield order + ":" + "".join(insert), b


def scan(edges, i, limit=HORIZON):
    """Cycle from a positive report at i. Measure each end after its contact.

    All amplitudes are Gaussian integers divided by 2**n after n gates.
    Scale final probabilities to one common denominator. The residual
    is a bound even if the unobserved tail never gives another report.
    """
    w = len(edges)
    x = dict.fromkeys({s for e in edges for s in e}, (0, 0))
    x[i] = (1, 0)
    start = next(k for k, e in enumerate(edges) if i in e)
    records = {j: [0] * (limit + 1) for j in END}
    last = w * (limit + 1) - start - 1
    for n in range(1, last + 1):
        turn, j = divmod(start + n, w)
        a, b = edges[j]
        u, v = x[a]
        r, s = x[b]
        # One gate. All nonparticipants keep their amplitudes.
        for k, (p, q) in x.items():
            if k not in (a, b):
                x[k] = (2 * p, 2 * q)
        x[a] = (u + v + r - s, v - u + r + s)
        x[b] = (u - v + r + s, v + u + s - r)
        if a in END:
            p, q = x[a]
            records[a][turn] = (p * p + q * q) << (2 * (last - n))
            x[a] = (0, 0)
    live = sum(p * p + q * q for p, q in x.values())
    assert live + sum(sum(a) for a in records.values()) == 4**last
    return records, 4**last, live


def discrepancy(counts, edges, i):
    # For each name both the source and the prediction allow the
    # entire silent remainder to turn into that name. Sample bounds
    # use the two binary events name and (name or silence).
    n = sum(counts.values())
    row, d, tail = scan(edges, i)
    miss = 0
    for j, q in row.items():
        v = sum(q)
        miss = max(
            miss,
            (v * n - (counts[j] + counts["?"]) * d),
            counts[j] * d - (v + tail) * n,
        )
    return F(miss, n * d), F(tail, d)


def infer(i, counts):
    assert set(counts) == set(END + "?")
    rows = []
    for key, edges in candidates():
        gap, residual = discrepancy(counts, edges, i)
        rows.append((gap, key, residual))
    rows.sort()
    allowed = [key for d, key, _ in rows if d <= EPS]
    return {
        "count": len(rows),
        "allowed": allowed,
        "allowed_at_looser_bound": [key for d, key, _ in rows if d <= LOOSE],
        "max_tail_bound": float(max(r[2] for r in rows)),
        "closest": [[key, float(g)] for g, key, _ in rows[:4]],
        "min_gap_by_size": {
            str(6 + k): float(
                min(d for d, h, _ in rows if len(h) == 5 + k and h not in allowed)
            )
            for k in range(EXTRA + 1)
        },
    }


def forecast(key, limit):
    # Only the inferred model and the requested length of the forecast enter.
    edges = dict(candidates())[key]
    table = {}
    for i in END:
        raw, d, _ = scan(edges, i, limit)
        table[i] = {j: [F(k, d) for k in v] for j, v in raw.items()}
    return table


def run():
    raw = json.loads(SOURCE.read_bytes())
    counts = raw["untimed"]
    readers = {i: infer(i, cs) for i, cs in counts.items()}
    n = min(sum(row.values()) for row in counts.values())
    return {
        "word_sha256": digest(SOURCE),
        "max_holders": 6 + EXTRA,
        "bound": str(EPS),
        "looser_bound": str(LOOSE),
        "union_risk": 2 * 2 * len(END) ** 2 * exp(-2 * n * float(EPS) ** 2),
        "readers": readers,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
