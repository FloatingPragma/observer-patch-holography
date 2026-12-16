"""Return from one identified opening on the full release, and a survival bound."""

from fractions import Fraction as F
from itertools import permutations
import json
from pathlib import Path

import numpy as np

from . import delayed_gap as gap, neutral_decoder

OUT = Path(__file__).with_suffix(".json")
TAU = F(141, 200)
LOSS = F(9, 200)


def certificate():
    # A lower bound on g sinc(w) for any of the three hops into vacancy.
    upper = (F(355, 113) / 4) ** 2 + F(1, 8) ** 2
    lower = F(333, 106) / 4 * (1 - upper / 6 + upper**2 / 120 - upper**3 / 5040)
    assert lower > TAU
    t, r = TAU, 1 - TAU**2
    b = np.array(
        [[1, 0, 0], [r / t, 1 / t, 0], [r / t**2, 2 * r / t**2, 1 / t**2]], dtype=object
    )
    mat = t * t * np.eye(3, dtype=int) - LOSS * (b.T @ b)
    minors = []
    for n in range(1, 4):
        det = 0
        for order in permutations(range(n)):
            sign = (-1) ** sum(
                x > y for k, x in enumerate(order) for y in order[k + 1 :]
            )
            term = sign
            for i, j in enumerate(order):
                term *= mat[i, j]
            det += term
        assert det > 0
        minors.append(str(det))
    return dict(hop_amplitude=str(TAU), loss_three=str(LOSS), leading_minors=minors)


def events(side, slots):
    """Outer prefix 440…445 plus only the two original seats exposed after B2."""
    result = {}
    for other, source in gap.source(side).items():
        w, v, phase, gates = gap.corridor(6, side, other)
        one = ((w[:, :6] != 0).sum(1) == 1) & ((w[:, :6] == 4).sum(1) == 1)
        isolated = one & (w[:, 5] == 0)
        compact = one & (w[:, 5] == 4)

        def add(name, amp):
            y = np.einsum("ai,ibj->abj", amp, source)
            result[name] = result.get(name, 0) + gap.pair.t.gram(y)

        for n in range(3, 17):
            v *= phase
            for i in np.flatnonzero(slots[440:447] == (n - 1) % 7):
                gates[i](v)
            if n == 9:
                add("gap9", v[isolated, 0])
                v = np.concatenate(
                    [v, v * isolated[:, None, None], v * (~isolated[:, None, None])],
                    axis=2,
                )
            if n == 10:
                add("gap10", v[isolated, 0, : len(source)])
        for name, mask in (("gap", isolated), ("compact", compact)):
            for key, branch in zip(
                ("free", "hit", "miss"), np.split(v[mask, 0], 3, axis=1), strict=True
            ):
                add(name + "16_" + key, branch)
    return {k: gap.pair.t.facts(v) for k, v in result.items()}


def report():
    holders, slots, manifest = neutral_decoder.chart()
    return dict(
        manifest=manifest,
        holders_443_to_449=list(map(int, holders[443:450])),
        links_443_to_448="".join("ABCDEFG"[k] for k in slots[443:449]),
        certificate=certificate(),
        unit=gap.pair.UNIT,
        N=events("N", slots),
        P=events("P", slots),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
