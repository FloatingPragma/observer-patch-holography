"""Exact separation work and energy enclosures after a second free release."""

from itertools import combinations
import json
from pathlib import Path

import numpy as np

from . import dipole_split as d

OUT = Path(__file__).with_suffix(".json")
START = 248
GROW = 288
STAGE = 444 - START


def move(x, q, side):
    """Prioritize the observed triple cuts. Everything is controlled by charge."""
    choices = [448, 452, *range(444, 455)]
    s = (q[:, :, None] * (x[:, :, None] <= choices)).sum(axis=1)
    ok = np.abs(s) == 1 if side == "N" else (s == 1) | (s == 2)
    assert np.all(ok.any(axis=1))
    idx = ok.argmax(axis=1)
    boundary = np.take(choices, idx)
    prefix = s[np.arange(len(x)), idx]
    right = np.where(prefix == 2, 192, 96)
    staged = x - STAGE
    return staged + right[:, None] - GROW * (x <= boundary[:, None]), prefix


def reach(a, b, slot):
    for t in range(1, 8):
        if slot[a - 1] == t:
            a -= 1
        if slot[b] == t:
            b += 1
    return [a, b]


def compact_images(slot):
    """All images of the original twelve sites over a free sweep."""
    images = {tuple(range(START, START + 12))}
    for t in range(1, 8):
        for i in np.flatnonzero(slot == t).tolist():
            if not START - 7 <= i <= START + 17:
                continue
            images |= {
                tuple(sorted(x + (x == i) - (x == i + 1) for x in y)) for y in images
            }
    return sorted(images)


def compact_ceiling(images):
    # U and vacancy both have zero charge. Include every order and placement.
    charges = np.zeros((13860, 12), int)
    for j, live in enumerate(combinations(range(12), 8)):
        charges[28 * j : 28 * (j + 1), list(live)] = 1
        for k, lows in enumerate(combinations(live, 2)):
            charges[28 * j + k, list(lows)] = -3
    squares = np.cumsum(charges, axis=1)[:, :-1] ** 2
    return int(max((squares @ np.diff(y)).max() for y in images))


def panel_max(a, b, positives, lowers, field):
    n = positives + lowers
    high = 0
    for low in combinations(range(n), lowers):
        q = np.ones(n, int)
        q[list(low)] = -3
        prices = (field + np.r_[0, np.cumsum(q)]) ** 2
        high = max(high, prices[1:-1].sum() + (b - a + 1 - n) * prices.max())
    return int(high)


def wide(slot, s):
    # s=1 also bounds N with either sign. Its two regions stay apart.
    a, b = reach(START + 96 * s - GROW, START + 96 * s - GROW + 10, slot)
    c, e = reach(START + 96 * s + 1, START + 96 * s + 11, slot)
    maximum = []
    for low in range(2):
        n = s + 3 * low
        maximum.append(
            9 * a
            + panel_max(a, b, n, low, -3)
            + (c - b) * (s - 3) ** 2
            + panel_max(c, e, 6 - n, 1 - low, s - 3)
        )
    return dict(left=[a, b], right=[c, e], vacancies=c - b - 1, P_caps=maximum)


def report():
    homes, slot = d.launch.n.chart()
    assert np.flatnonzero(slot == 7).tolist() == [45]
    assert slot[443:].max() < 5
    images = compact_images(slot)
    a, b = reach(START, START + 11, slot)
    x, y = wide(slot, 1), wide(slot, 2)
    prior = json.loads(d.OUT.read_bytes())
    return dict(
        manifest=prior["manifest"],
        opening_at=14,
        free_stop=21,
        compact=[a, b],
        compact_support_images=len(images),
        N_and_P_prefix_1=x,
        P_prefix_2=y,
        N_compact_ceiling=compact_ceiling(images),
        N_wide_floor=12 + x["vacancies"],
        P_compact_floor=9 * a + 11,
        P_wide_ceiling=max(*x["P_caps"], *y["P_caps"]),
        boundary_holders={
            str(i): homes[i]
            for i in sorted({a, b, *x["left"], *x["right"], *y["left"], *y["right"]})
        },
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
