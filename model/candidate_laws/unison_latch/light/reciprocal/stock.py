"""First-word entropy on the controlled L1 preparations at homes 37 and 8."""

from collections import Counter
from fractions import Fraction as Q
import json
from math import log
from pathlib import Path

from ....unison_reply import packet
from ..refinement import read
from . import radial, seats

OUT = Path(__file__).with_suffix(".json")
WORDS = (40, 30, 28)
FULL = Q(4, 5)


def law_at(counts, q, coarse=False):
    """Probability weights before the opening, counting distinct reports once."""
    joint = Counter()
    for group, weight in zip(counts, [1 - q, q], strict=True):
        for (c, d), n in group.items():
            joint[(int(c == 28) if coarse else c, d)] += weight * Q(n, group.total())
    p = [sum(v for (_, d), v in joint.items() if d == w) for w in WORDS]
    sizes = [sum(d == w for _, d in joint) for w in WORDS]
    ref = [Q(k, len(joint)) for k in sizes]
    entropy = -sum(x * log(x) for x in p)
    capacity = sum(x * log(k) for x, k in zip(p, sizes, strict=True))
    divergence = sum(x * log(x / r) for x, r in zip(p, ref, strict=True))
    if abs(entropy + capacity + divergence - log(len(joint))) > 1e-13:
        raise ValueError("record bound")
    return dict(
        q=str(q),
        reports={f"{c}/{d}": str(x) for (c, d), x in sorted(joint.items())},
        multiplicities=sizes,
        probabilities=list(map(str, p)),
        saturated=p == ref,
        entropy=entropy,
        capacity=capacity,
        gap=divergence,
    )


def slopes(counts, coarse=False):
    def marginal(group):
        return [
            Q(sum(m for (_, d), m in group.items() if d == w), group.total())
            for w in WORDS
        ]

    dp = [y - x for x, y in zip(*map(marginal, counts), strict=True)]
    ref = law_at(counts, FULL, coarse)
    ds = -sum(d * log(Q(p)) for d, p in zip(dp, ref["probabilities"], strict=True))
    dk = sum(d * log(k) for d, k in zip(dp, ref["multiplicities"], strict=True))
    return dict(
        dp=list(map(str, dp)),
        entropy=ds,
        capacity=dk,
        stock_residual=ds + dk,
        unchanged_area_residual=ds,
    )


def report():
    records = dict(seats.load())
    counts = [Counter(), Counter()]
    info = records[seats.ARMS[0]][0]
    for arm, (i, _, _) in records.items():
        if i["faces"] != info["faces"]:
            raise ValueError("sites")
        c, d = read.words(i)[0, [37, 8], 0]
        counts[arm[0]][int(c), int(d)] += 1
    slot, models = radial.frames(info)
    fit = radial.fit(
        {str(k): v for k, v in records.items()}, slot, {"patch": models["patch"]}
    )
    times = fit["summary"]["patch"]
    return dict(
        receipts=[packet.digest(p) for p in (seats.BOOK, seats.DATA)],
        arms=[{f"{c}/{d}": n for (c, d), n in sorted(row.items())} for row in counts],
        ordered_words=list(WORDS),
        mixes=[
            law_at(counts, q) for q in (Q(1, 6), FULL - Q(1, 20), FULL, FULL + Q(1, 20))
        ],
        slopes=slopes(counts),
        coarse=law_at(counts, FULL, True),
        coarse_slopes=slopes(counts, True),
        writes=fit["writes"],
        timing=times,
    )


if __name__ == "__main__":
    result = report()
    print(result["arms"], result["slopes"], result["timing"])
    OUT.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
