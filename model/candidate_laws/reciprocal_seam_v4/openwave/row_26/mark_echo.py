"""Clock pilot on the signed pulse and a bound for arbitrary local histories."""

from itertools import product
import json
from math import pi, sqrt
from pathlib import Path

import numpy as np

from . import fair_markers as f
from . import signed_marks as s

OUT = Path(__file__).with_suffix(".json")
N = 960
WIDTH = 1 / 80


def distinguish(loads, t):
    """Exact distance from the blank, and its sharp slope, for loads b_j w_j."""
    zero, odd, even = 1.0, 0.0, 0.0  # even excludes the blank
    total = pairs = 0.0
    for a in loads:
        pairs += total * a
        total += a
        x = t * a
        zero, odd, even = (
            zero / (1 + x),
            (odd + x * (zero + even)) / (1 + x),
            (even + x * odd) / (1 + x),
        )
    return (odd + sqrt(odd**2 + 4 * even)) / 2, (total + sqrt(total**2 + 4 * pairs)) / 2


def sweep(data, reverse=False):
    out = data.copy()
    a = (1 + 1j) / 2 if reverse else (1 - 1j) / 2
    for p in (1, 0) if reverse else (0, 1):
        x = out[p : len(out) - p].reshape(-1, 2, 2)
        x[:] = a * x + (1 - a) * x[:, ::-1]
    return out


def packet():
    """At the centre, each term has propagated only centre minus insertion time."""
    k, g = s.shape(WIDTH, N)
    c = int(k[len(k) // 2])
    length, origin = s.guide.geometry(len(g) // 2 + 1)
    base = np.zeros((length, 2), complex)
    base[origin : origin + 4] = s.guide.PILOTS
    profiles = {0: base}
    for i in range(1, len(g) // 2 + 2):
        profiles[i] = sweep(profiles[i - 1])
        profiles[-i] = sweep(profiles[1 - i], True)

    def sample(n):
        return sqrt(pi) * sum(
            z * np.outer(*profiles[n - j].T) for j, z in zip(k, g, strict=True)
        )

    pulse = sample(c)
    cost = -N * np.vdot(pulse, sample(c + 1)).imag
    return c, origin, pulse, cost


def effects(side):
    """Both front hits followed by the first three echo tests on fresh copies."""
    sender = f.SENDER
    receiver = sender + side
    start = int(side > 0)
    code = ((),) + tuple((i,) for i in range(f.s.SIZE))
    n = len(code)
    hits = np.zeros((4, n, n), complex)
    for names in product((1, 2), repeat=2):
        state = f.columns(code)
        for step in range(start + 8):
            if step:
                state = f.visit(state, step)
            age = step - start
            if age in (0, 2):
                state = f.exchange(state, sender, names[age // 2])
            if age == 1:
                state = f.exchange(f.answer(state, receiver, True), receiver, 1)
            if age == 3:
                state = f.answer(state, receiver, True)
                assert all(w.count(3) == 1 for w in state)
                hits[0] += f.effect(state, n) / 4
            if age == 4:
                assert not f.answer(state, sender, True)
            if age >= 5:
                hits[age - 4] += f.effect(f.answer(state, sender, True), n) / 4
    return hits


def report():
    centre, tap, pulse, cost = packet()
    b = float(np.vdot(pulse, pulse).real)
    _, first = s.guide.geometry(s.guide.HORIZON)
    # E is untouched. A D mark beyond the cone has the blank response.
    region = pulse[:, tap - f.s.START : tap - f.s.START + f.s.SIZE]
    rows = []
    for side in (-1, 1):
        operators = effects(side)
        raw = operators[:, 0, 0].real
        delta = operators[-1, 1:, 1:] - raw[-1] * np.eye(region.shape[1])
        slope = float(np.vdot(region, region @ delta.T).real)
        rows.append(
            dict(
                side=side,
                sender=first + 3,
                receiver=first + 3 + side,
                first_send_after_centre=int(side > 0),
                both=raw[0],
                blank=raw[1:].tolist(),
                late_slope=slope,
                late_at_unit_load=raw[-1] + slope / (1 + b),
            )
        )
    k = N**4
    return dict(
        scope="Prepared guides. D echo conditioned only on fixed settings. Continuing writes.",
        width=WIDTH,
        sweeps=N,
        centre=centre,
        holders=s.guide.geometry(s.guide.HORIZON)[0],
        b=b,
        blank=1 / (1 + b),
        M=cost,
        E=cost / 2,
        controls=rows,
        equal_pairs=k,
        one_pair_slope_bound=b / k,
        two_pair_slope_bound=distinguish([b / k, b / k], 0)[1],
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
