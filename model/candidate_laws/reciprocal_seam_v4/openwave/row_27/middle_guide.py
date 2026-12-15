"""Same-copy outbound pair and a causal return of the second mark."""

from fractions import Fraction
import json
from pathlib import Path

import numpy as np

from ..row_26 import fair_markers as f

OUT = Path(__file__).with_suffix(".json")
SENDER = 7
ARM = {"blank": (1, 0, 0, 0, 0), "D": (0, 1, 1, -1, -1)}


def outbound(offset, sends=(0, 2)):
    """Retain the unnormalized branch on which the relay settings differ."""
    d, start = abs(offset), int(offset > 0)
    if d not in f.s.DISTANCES:
        raise ValueError("distance")
    relay = SENDER + offset
    state = f.columns(f.CODE)
    for step in range(start + 3 + d):
        if step:
            state = f.visit(state, step)
        if step - start in sends:
            state = f.exchange(state, SENDER, 1)
        if step == start + d:
            state = f.exchange(f.answer(state, relay, True), relay, 1)
    return f.answer(state, relay, True)


def norms(state, vector):
    """Use dyadic amplitudes and exact final squares, normalizing the input only."""

    def square(row):
        z = sum(x * y for x, y in zip(row, vector, strict=True))
        return Fraction(z.real) ** 2 + Fraction(z.imag) ** 2

    return sum(map(square, state.values()), Fraction()) / sum(x * x for x in vector)


def trial(offset):
    d, start = abs(offset), int(offset > 0)
    relay = SENDER + offset
    both = outbound(offset)
    assert np.array_equal(f.effect(both, 5), np.eye(5) / 4**d)
    assert all(w.count(3) == 1 for w in both)
    # OFF removes the only surviving 3. The miss branches agree on ON and OFF.
    assert all(3 not in w for w in f.exchange(both, relay, 1))
    echo = start + 3 + 2 * d
    later = {k: [] for k in ARM}
    for step in range(start + 3 + d, echo + 3):
        both = f.visit(both, step)
        hit = f.answer(both, SENDER, True)
        if step < echo:
            assert not hit
            continue
        if step == echo:
            assert np.array_equal(f.effect(hit, 5), np.eye(5) / 2 ** (3 * d + 1))
        for k, x in ARM.items():
            later[k].append(str(norms(hit, x)))
    return dict(
        receiver=relay,
        sends=[start, start + 2],
        arrivals=[start + d, start + 2 + d],
        echo=echo,
        both=str(Fraction(1, 4**d)),
        echo_and_next_two=later,
    )


def report():
    return dict(
        sender=SENDER,
        trials=[trial(side * d) for side in (1, -1) for d in f.s.DISTANCES],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
