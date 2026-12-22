"""All possible carried orientations using delivered counts only."""

import math
from functools import lru_cache
import numpy as np
from ...unison_tally.meters import require
from ...unison_counterflow.node import obs, Band

U = 1000000
ZERO = (1, 0, 0, 0)


def multiply(s, t):
    a, b, c, d = s
    e, f, g, h = t
    q = (
        a * e - b * f - c * g - d * h,
        b * e + a * f + c * h - d * g,
        c * e + a * g + d * f - b * h,
        d * e + a * h + b * g - c * f,
    )
    div = math.gcd(*q)
    return tuple(x // div for x in q)


@lru_cache(None)
def update(state, x, y, arm):
    def quarter(i, j):
        q = [1, 0, 0, 0]
        q[4 - i - j] = -1 if (i + 1) % 3 == j else 1
        return tuple(q)

    word = dict(
        native="a",
        blind="a",
        circle="aaaa",
        double="aaaaaaaa",
        alternate="aabbaabb",
        grouped="aaaabbbb",
    )[arm]
    if x == y or not (0 <= x < 3 and 0 <= y < 3):
        raise ValueError("distinct channels required")
    for ch in word:
        state = multiply(quarter(x, y if ch == "a" else 3 - x - y), state)
    return state


def group():
    s = {ZERO}
    while True:
        t = {
            update(q, x, y, "native")
            for q in s
            for x in range(3)
            for y in range(3)
            if x != y
        }
        if t <= s:
            return frozenset(s)
        s |= t


ALL = group()
require(len(ALL) == 48, "orientation group")


def edge(i, j):
    return min(i, j), max(i, j)


def candidates(near, data, arm):
    # Never use the clocks or changes of current to select a lift.
    r, n = data.shape[:2]
    contacts = data[:, :, 6:84].reshape(r, n, 3, 26)
    meter = data[:, :, 102:-2].reshape(r, n, 3, 12)
    hit = data[:, :, 3:6]
    links = {
        (i, int(j)): (k, list(near[j]).index(i))
        for i, row in enumerate(near)
        for k, j in enumerate(row)
        if i < j
    }
    old = {}
    for t in range(r):
        now = {}
        count = hit[t].sum(axis=1)
        vertex = {}
        if t > 0:
            # At the opening a charge at rest at a vertex can change
            # contact without travel. Never attribute a unique origin.
            for (i, j), states in old.items():
                k = links[i, j][0]
                z = contacts[t - 1, i, k]
                if z[8] <= z[10] - U + 2:
                    vertex.setdefault(i, set()).update(states)
                if z[8] >= U - 2:
                    vertex.setdefault(j, set()).update(states)
        for (i, j), (k, l) in links.items():
            z = contacts[t, i, k]
            if z[10] == 0:
                continue
            born = 2 * abs(z[9]) + abs(meter[t, i, k, 9]) + abs(meter[t, j, l, 9])
            rest = z[10] - born
            require(rest >= 0, "opening occupation")
            s = set([ZERO]) if born else set()
            if rest:
                if max(count[i], count[j]) > U:
                    s.update(ALL)
                else:
                    for h, y in ((i, k), (j, l)):
                        d = meter[t, h, y, 4]
                        if d == 0:
                            continue
                        require(d == U and count[h] == U, "exit")
                        x = int(hit[t, h].argmax())
                        require(x != y, "distinct")
                        start = edge(h, int(near[h, x]))
                        prior = set(old.get(start, ()))
                        prior.update(vertex.get(h, ()))
                        require(prior, "incoming")
                        s.update(update(q, x, y, arm) for q in prior)
                        rest -= d
                    require(rest >= 0, "exit account")
                    if rest:
                        s.update(old.get((i, j), ()))
                        s.update(vertex.get(i, ()))
                        s.update(vertex.get(j, ()))
            require(s, "unassigned occupancy")
            now[i, j] = frozenset(s)
        yield now
        old = now


def tap(q, E, p):
    # The possible position of the original first column is a nuisance.
    a, b, c, d = q
    norm = (Band(a * a + b * b + c * c + d * d)).root()
    z = (a / norm, -d / norm)
    mag = Band(a * a + d * d) / (a * a + b * b + c * c + d * d)
    for sign in (-1, 1):
        f = obs(E) + sign * obs(p)
        g = obs(E) - sign * obs(p)
        if f.l <= 0 or g.l <= 0:
            continue
        gain = 2 * f / (f + f * mag + g * (1 - mag))
        yield tuple(gain * x for x in z)


def inspect(qs, record, taps):
    # Match the normalized response against the still-running reference.
    a, b, c, d = [obs(v / U) for v in taps]
    # A weaker reference and a stronger test tap can give the same product.
    # The reference has unit visibility and the test cannot exceed it.
    if not (a * a + b * b).admits(1) or (c * c + d * d).l > 1:
        return False
    real = a * c + b * d
    imag = a * d - b * c
    E, p = record[[11, 16]] / U
    return any(
        (r - real).admits(0) and (im - imag).admits(0)
        for q in qs
        for r, im in tap(q, E, p)
    )
