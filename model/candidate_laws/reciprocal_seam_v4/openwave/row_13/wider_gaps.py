"""Three free triples moving apart from an idle price of fifteen."""

from cmath import exp
from functools import cache
import json
from math import cos, hypot, pi, sin
from pathlib import Path

import numpy as np

from . import first_credit as first

OUT = Path(__file__).with_suffix(".json")
START = (444, 445, 446, 449, 450, 451, 453, 454, 455)
END = (443, 444, 445, 448, 449, 450, 453, 454, 455)
CHECK = (447, 452)
LEFT = 438
Q = {0: 0, 1: 1, 4: 0, 5: -3}


def events(slots):
    return [
        (n, k)
        for n in range(13, 27)
        for k in [None]
        + [j for j in range(LEFT - 1, 455) if slots[j] == 1 + (n - 1) % 7]
    ]


def swap(pos, k):
    return tuple(sorted(i + (i == k) - (i == k + 1) for i in pos))


def paths(slots, marker=CHECK):
    # Intersect forward and backward reach, imposing the two local
    # yes answers at the idle visit. Other intermediate filters are
    # algebraic pruning of zero contributions, not measurements.
    ops = events(slots)
    front = [{START}]
    for n, k in ops:
        prev = front[-1]
        if k is not None:
            if k == LEFT - 1:
                assert all(p[0] > LEFT for p in prev)
            prev = prev | {swap(p, k) for p in prev}
        if n == 19:
            prev = {p for p in prev if set(marker).isdisjoint(p)}
        front.append(prev)
    front[-1] &= {END}
    for i in range(len(ops) - 1, -1, -1):
        _, k = ops[i]
        tail = front[i + 1]
        front[i] &= tail if k is None else tail | {swap(p, k) for p in tail}
    return front


def word(pos, labels):
    w = [0] * (456 - LEFT)
    for i, a in zip(pos, labels, strict=True):
        w[i - LEFT] = a
    return tuple(w)


def price(w):
    # Keep the same 444-cut prefix subtraction as first_credit.
    s = 0
    energy = 0
    for a in reversed(w):
        energy += s * s
        s += Q[a]
    return energy - (444 - LEFT) * s * s


@cache
def block(delta):
    g = pi / 4
    z = delta / 216
    h = hypot(g, z)
    amp = exp(-1j * (g + z))
    return amp * (cos(h) + 1j * z * sin(h) / h), amp * 1j * g * sin(h) / h


def propagate(labels, ops, allowed):
    y = {word(START, labels): 1}
    for (_, k), support in zip(ops, allowed[1:], strict=True):
        if k is None:
            y = {w: x * exp(-1j * price(w) / 108) for w, x in y.items()}
        else:
            i = k - LEFT
            if i >= 0:
                out = {}
                for w, x in y.items():
                    if w[i] == w[i + 1]:
                        # Every CC is within a fixed even pair.
                        out[w] = out.get(w, 0) + x
                    else:
                        z = w[:i] + (w[i + 1], w[i]) + w[i + 2 :]
                        for a, b in zip(
                            (w, z), block(price(z) - price(w)), strict=True
                        ):
                            out[a] = out.get(a, 0) + b * x
                y = out
        y = {
            w: x
            for w, x in y.items()
            if tuple(j for j, c in enumerate(w, LEFT) if c) in support
        }
    return y.get(word(END, labels), 0)


def launch(side, slots):
    _, _, w, energy, signals = first.arrival(side, slots)
    result = {}
    for x, e, v in zip(w, energy, signals, strict=True):
        if e == 15 and tuple(444 + j for j in np.flatnonzero(x)) == START:
            result[tuple(int(i) for i in x if i)] = v
    return result


def run(side, slots, support):
    ops = events(slots)
    data = launch(side, slots)
    rates = []
    start = np.zeros((2, 2), complex)
    end = start.copy()
    high = start.copy()
    for labels, v in data.items():
        a = propagate(labels, ops, support)
        u = v[:2] - v[2:]
        high += abs(a) ** 2 * np.outer(u.conj(), u)
        z = np.outer(v[:2].conj(), v[:2])
        start += z
        end += abs(a) ** 2 * z
        rates.append(
            dict(
                labels=labels,
                terminal=price(word(END, labels)),
                conditional=abs(a) ** 2,
            )
        )
    return dict(
        rows=rates,
        initial=first.d.t.facts(start),
        final=first.d.t.facts(end * 10**6),
        high=first.d.t.facts(high * 10**6),
    )


def report():
    hosts, slots = first.d.launch.n.chart()
    support = paths(slots)
    assert all(p[i] + 1 < p[i + 1] for s in support for p in s for i in (2, 5))
    return dict(
        manifest=json.loads(first.OUT.read_bytes())["manifest"],
        check_homes=[hosts[k] for k in CHECK],
        first=START,
        second=END,
        initial_scale=10**12,
        final_and_high_scale=10**18,
        **{s: run(s, slots, support) for s in "NP"},
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
