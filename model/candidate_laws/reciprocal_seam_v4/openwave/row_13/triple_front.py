"""Four terminal occupancy checks and the three-link interference control."""

import json
from pathlib import Path

from flint import arb, ctx

from . import work_order

OUT = Path(__file__).with_suffix(".json")
STOPS = {1: (220,), 2: (219, 221), 6: (222,), 8: (220,)}
NAMES = ("CCL", "CLC", "LCC")
SCALE = 10**10


def rates(word):
    field = -3
    g = arb.pi() / 4
    for name in word:
        after = field + (1 if name == "C" else -3)
        phase = arb(field**2 - after**2) / 216
        h = (g * g + phase * phase).sqrt()
        yield (g * h.sin() / h) ** 2
        field = after


def certify(word):
    p, q, r = rates(word)

    def secular(j):
        x = 4 * arb(j) / SCALE
        return 1 - p * (1 - q) / x + (1 - p) * (1 - q) / (1 - x) + q / (1 - r - x)

    lo, hi = SCALE // 100, SCALE // 20
    assert 4 * arb(hi) / SCALE < 1 - r
    assert secular(lo) < 0 < secular(hi)
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if secular(mid) < 0:
            lo = mid
        else:
            hi = mid
    assert secular(lo) < 0 < secular(hi)
    same = p * q * r + (1 - p) * (1 - q) * (1 - r)
    return {
        "four_stop_minimum_lower": lo,
        "all_same_side_upper": int((SCALE * same).ceil().unique_fmpz()),
    }


def read():
    holders, times, manifest = work_order.chart()
    assert times[216:225].tolist() == [1, 3, 2, 1, 0, 1, 5, 4, 3]
    assert times[[215, 220, 227]].tolist() == [0, 0, 0]
    with ctx.workdps(50):
        return {
            "manifest": manifest,
            "holders_219_to_224": holders[219:225],
            "A_control_links": [holders[i : i + 2] for i in (215, 220, 227)],
            "scale": SCALE,
            "orders": {name: certify(name) for name in NAMES},
        }


if __name__ == "__main__":
    OUT.write_text(json.dumps(read(), indent=2) + "\n")
