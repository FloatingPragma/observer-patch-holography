"""Three cumulative deadlines on one D record from the signed-pulse preparation."""

from fractions import Fraction
from functools import cache
from itertools import product
import json
from pathlib import Path

import numpy as np

from . import fair_markers as f
from . import mark_echo as m

OUT = Path(__file__).with_suffix(".json")
SIZE = 24
SENDER = 11
D = 4
STOPS = (3, 6, 9)
CODE = ((),) + tuple((h,) for h in range(SIZE))


def polynomial(p):
    a, b, c = p
    return (b - a) ** 2 - a * c


def derivative(p, dp):
    a, b, c = p
    u, v, w = dp
    return 2 * (b - a) * (v - u) - a * w - c * u


@cache
def effects(offset, every):
    """All attempts. Keep only branches whose joint report can say yes."""
    relay = SENDER + offset
    d = abs(offset)
    start = int(offset > 0)
    hit = np.zeros((STOPS[-1], len(CODE), len(CODE)), complex)
    for first, second in product((1, 2), repeat=2):
        state = f.columns(CODE)
        for count in range(start + 2 + STOPS[-1] + 1):
            if count:
                state = f.visit(state, count)
            age = count - start
            if age in (0, 2):
                state = f.exchange(state, SENDER, first if age == 0 else second)
            if age == d:
                state = f.exchange(f.answer(state, relay, True), relay, 1)
            if age == d + 2:
                state = f.answer(state, relay, True)
                assert all(w.count(3) == 1 for w in state)
            elapsed = age - 2
            if elapsed >= 2 * d + 1 and (every or elapsed in STOPS):
                click = f.answer(state, SENDER, True)
                hit[elapsed - 1] += f.effect(click, len(CODE)) / 4
                state = f.answer(state, SENDER, False)
    return hit.cumsum(axis=0)


def pooled(every=False):
    all_writes = sum(
        (2 * abs(k) - 1) * effects(k, every) for k in range(-D, D + 1) if k
    ) / (2 * D**2)
    return all_writes[np.asarray(STOPS) - 1]


def corrected(late, *, nearest=False, z=0.0):
    """Weight matched attempts by the prompt calibration at their distance."""
    ops = np.zeros((3, len(CODE), len(CODE)), complex)
    bins = np.arange(D + 1) / D
    if z:
        bins = np.sinh(z * np.arange(D + 1)) / np.sinh(z * D)
    for d, weight in enumerate(np.diff(bins**2), 1):
        prompt = 2 ** (-3 * d - 3)
        for side in (-1, 1):
            data = effects(d * side, True)
            for i in range(d, 4):
                stop = i if late else d
                if nearest and d == 1:
                    stop = min(i, 2)
                ops[i - 1] += weight * data[2 * stop] / (2 * prompt)
    return ops


def dark(z=0.0):
    """Allow a second opportunity only at the nearest relay, elapsed five."""
    return corrected(False, nearest=True, z=z)


def report():
    centre, tap, pulse, price = m.packet()
    region = pulse[:, tap + 3 - SENDER : tap + 3 - SENDER + SIZE]
    rows = []
    for label, ops in (
        ("deadlines only", pooled()),
        ("each write", pooled(True)),
        ("corrected prompt", corrected(False)),
        ("corrected include late", corrected(True)),
        ("corrected plus nearest at five", dark()),
        ("hyperbolic lottery plus nearest at five", dark(2 / 75)),
    ):
        blank = ops[:, 0, 0].real
        delta = ops[:, 1:, 1:] - blank[:, None, None] * np.eye(SIZE)
        slope = np.array([np.vdot(region, region @ a.T).real for a in delta])
        rows.append(
            dict(
                monitor=label,
                blank=[
                    str(Fraction(x)) if not label.startswith("hyperbolic") else str(x)
                    for x in blank
                ],
                slope=slope.tolist(),
                polynomial=polynomial(blank),
                derivative=derivative(blank, slope),
                third_over_first=blank[2] / blank[0],
            )
        )
    return dict(
        scope="Matched D reports including every failure. One prepared pair, no spherical assignment.",
        sender=1545,
        centre=centre,
        width=m.WIDTH,
        weight_one_E=price / 2,
        after_second=STOPS,
        corrected_after_second=(3, 5, 7),
        monitors=rows,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
