"""Decode terminal stock events with disjoint neutral exchange signs."""

from fractions import Fraction as F
import json
from math import isqrt
from pathlib import Path

from .work_order import chart


def gain(size, m):
    """Probability of m odd pairs on the kernel of upper removal."""
    if m == 1 and size % 2 == 0:
        return F(size, 2 * (size - 1))
    if m == 2 and size % 2 == 1 and size >= 5:
        return F(size - 1, 4 * size)
    raise ValueError("Expected one upper on even size or two on odd size")


def score(size, odd, target):
    """On acceptance, signed weight for one proposed subset of upper seats."""
    if len(odd) != len(target):
        raise ValueError("Supply all odd pairs on an accepted trial")
    ends = {x for pair in odd for x in pair}
    if len(target) == 1:
        return int(target[0] in ends) - F(1, size)
    i, k = target
    x, y = i in ends, k in ends
    same = any(i in pair and k in pair for pair in odd)
    return (
        int(x and y and not same)
        - F(x + y - same, size - 2)
        + F(2, (size - 1) * (size - 2))
    )


def launch(m):
    size = 447 + m
    p = F(2, size) if m == 1 else (4 - F(6, size - 1)) / (size - 2)
    return {
        "neutral_seats": size,
        "kernel_acceptance": str(gain(size, m)),
        "low_pair_leakage": str(p),
        "low_pair_acceptance": str(gain(size, m) * (1 - p)),
        "absolute_bias_upper_billionths": 1
        + isqrt(10**18 * p.numerator // p.denominator),
    }


def meeting(phase):
    """Crossing of 442-443 on B9. Phase multiplies the right lobe."""
    a, b = (1 - 1j) / 2, (1 + 1j) / 2
    left, right = -b / 2, phase * b**2 / 2
    return 0.5 - abs(left) ** 2 + abs(a * left + b * right) ** 2


def receipt():
    holders, slots, manifest = chart()
    phi = (1 + 1j) / 2**0.5
    return {
        "manifest": manifest,
        "holders_439_to_455": list(map(int, holders[439:])),
        "links_439_to_454": "".join("ABCDEFG"[k] for k in slots[439:]),
        "N": launch(1),
        "P": launch(2),
        "B9_upper_left_trillionths": {
            s: round(1e12 * p)
            for s, p in (
                ("plus", meeting(phi)),
                ("minus", meeting(-phi)),
                ("relative_phase_erased", (meeting(phi) + meeting(-phi)) / 2),
            )
        },
    }


if __name__ == "__main__":
    Path(__file__).with_suffix(".json").write_text(
        json.dumps(receipt(), indent=2) + "\n"
    )
