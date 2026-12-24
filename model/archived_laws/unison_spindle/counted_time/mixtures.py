"""Remove equal rates and all bounds on drift for stationary mixtures."""

from fractions import Fraction
import json
import numpy as np
from . import certificate as c
from .pairs import Comparisons

CHANNELS = ("events", "local", "front")


def by_sender(table, x, k):
    """Sum over centres first, with one gain per originating home."""
    gaps = table.d[x]
    slots = np.maximum(k + 1 - 2 * table.tip[:, x], 0)
    # Row i, column y counts sends x -> y in the return interval at i.
    sends = np.maximum(k + 1 - table.tip[:, x, None] - gaps - table.tip, 0).sum(axis=0)
    size = np.bincount(gaps)
    count = np.zeros_like(size)
    np.add.at(count, gaps, sends)
    front = sum(Fraction(int(a), int(b)) for a, b in zip(count[1:], size[1:]))
    return (
        Fraction(int(slots.sum())),
        Fraction(int((slots * (slots - 1) // 2).sum())),
        front,
    )


def columns(table, k):
    centres = []
    sources = []
    for i in range(len(table.d)):
        n = int(np.maximum(k + 1 - 2 * table.tip[i], 0).sum())
        centres.append((Fraction(n), *table.count(i, i, k)))
        sources.append(by_sender(table, i, k))
    if [sum(v) for v in zip(*centres)] != [sum(v) for v in zip(*sources)]:
        raise ValueError("two sums disagree")
    return {"centre": centres, "source": sources}


def compare(parents, k=8, m=5):
    if k * m + 1 > c.LENGTH:
        raise ValueError("outside the window")
    table = Comparisons(parents)
    small = columns(table, k)
    large = columns(table, m * k)
    result = {}
    for group in small:
        block = {}
        for h, name in enumerate(CHANNELS):
            ratios = [
                m**4 * a[h] / b[h]
                for a, b in zip(small[group], large[group], strict=True)
            ]
            w = min(ratios)
            block[name] = dict(
                minimum=str(w),
                home=ratios.index(w),
                excluded=sum(5 * r > 7 for r in ratios),
            )
        result[group] = block
    return result


if __name__ == "__main__":
    print(json.dumps(compare(c.deliveries()[0]), indent=2))
