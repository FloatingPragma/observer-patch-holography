"""Local identical inputs and a full forecast with future arrivals withheld."""

from collections import Counter
from fractions import Fraction as Q
import json

import numpy as np

from ..hinge import law
from ..hinge.screen import Screen
from .read import back, first, sign
from .replay import LENGTH, digest, execute, independent, toggle


def layout(s):
    """Choose from incidence alone. The mediator and source have no reversal."""
    parent, _ = law.tree(s, 0)
    for h, tri in enumerate(s.homes):
        sides = [
            i
            for i in range(3)
            if parent[tri[i]] == tri[(i + 1) % 3] or parent[tri[(i + 1) % 3]] == tri[i]
        ]
        if len(sides) != 2:
            continue
        k = next(i for i in range(3) if i not in sides)
        relay = int(s.across[h, k])
        one = set(s.across[h])
        two = Counter(int(v) for j in one for v in s.across[j])
        three = {int(v) for j in two for v in s.across[j]}
        for z in sorted(map(int, s.across[relay])):
            if z != h and z not in one and two[z] == 1 and z not in three:
                return h, sides, k, relay, z
    return None


def distinguish(level):
    s = Screen(level)
    choice = layout(s)
    if choice is None:
        return {"absent": True}
    h, sides, k, relay, z = choice
    probe = execute(s, law.opening(s, 14130150))
    blank = -np.sign(probe[0]).astype(np.int8)
    cases = {}
    for mask in range(4):
        op = toggle(
            s, blank, h, [side for i, side in enumerate(sides) if mask >> i & 1]
        )
        changed = toggle(s, op, z, range(3))
        for control in (False, True):
            x = execute(s, op, control=control)
            y = execute(s, changed, control=control)
            if not control:
                independent(s, op, 0, None, x)
                independent(s, changed, 0, None, y)
            assert back(x[0], s, h) == back(y[0], s, h)
            assert np.array_equal(x[0, h], y[0, h])
            assert np.array_equal(x[2, h], y[2, h])
            delta = x[1, h] - y[1, h]
            assert np.flatnonzero(delta).tolist() == [k]
            orient = tuple(map(sign, back(x[0], s, h)))
            measured = tuple(
                orientation * (a - b) / delta[k]
                for a, b, orientation in zip(
                    back(x[3], s, h), back(y[3], s, h), orient, strict=True
                )
            )
            r = 0 if control else mask.bit_count()
            assert measured == (Q(4 * r, (3 + r) ** 2),) * 3
            label = "hinge" if control else "return"
            cases[f"{mask}-{label}"] = dict(
                original=digest(x),
                change=digest(y),
                third=list(map(str, x[2, h])),
                fourth=list(map(str, back(x[3], s, h))),
                alternate=list(map(str, back(y[3], s, h))),
                ratio=str(measured[0]),
            )
    return dict(
        home=h,
        via=relay,
        source=z,
        entry=k,
        repairs=sides,
        blank=digest(probe),
        cases=cases,
    )


def common(s, h, orient, previous, later):
    u = {
        x + sgn * y
        for x, y, sgn in zip(previous[h], back(later, s, h), orient, strict=True)
    }
    if len(u) != 1:
        raise ValueError("Receivers disagree")
    return u.pop()


def identify(s, h, orient, rows):
    """Use only the two incoming triples and the second and third replies."""
    a, b, c = rows
    u = common(s, h, orient, a, b)
    v = common(s, h, orient, b, c)
    factor = sum(a[h]) + sum(b[h]) - 3 * u
    choices = [q for q in (3, 4, 5) if q * (v - u) == 2 * factor]
    if not choices:
        raise ValueError("No compatible coefficient")
    return choices, v


def forecast(s, prefix, horizon):
    """Freeze a packet reader at four triplets. No later inputs or first-gain lookup."""
    a, b, c, d = prefix
    rates = []
    terms = []
    initial_ties = []
    unresolved = []
    signs = []
    for h in range(s.n_homes):
        marks = tuple(map(sign, back(a, s, h)))
        signs.append(marks)
        choices, _ = identify(s, h, marks, (a, b, c))
        if len(choices) > 1:
            initial_ties.append(h)
        check, w = identify(s, h, marks, (b, c, d))
        consistent = set(choices).intersection(check)
        if not consistent:
            raise ValueError("The fourth arrival refutes the inferred coefficient")
        if len(consistent) > 1:
            unresolved.append(h)
        terms.append(w)
        rates.append(Q(2, consistent.pop()) if len(consistent) == 1 else None)
    if unresolved:
        return initial_ties, unresolved, rates, None
    later = []
    for _ in range(horizon - len(prefix)):
        nxt = np.empty_like(d)
        for h, p in enumerate(rates):
            terms[h] = p * (sum(d[h]) + sum(c[h])) + (1 - 3 * p) * terms[h]
            for i, j in enumerate(s.across[h]):
                nxt[j, s.back[h, i]] = signs[h][i] * (terms[h] - d[h, i])
        later.append(nxt)
        c, d = d, nxt
    return initial_ties, unresolved, rates, np.array(later)


def whole(level, seed):
    s = Screen(level)
    op = law.opening(s, seed)
    x = execute(s, op)
    independent(s, op, 0, None, x)
    ties, missing, rates, out = forecast(s, x[:4], LENGTH)
    for h, p in enumerate(rates):
        if p is not None:
            assert p == Q(2, first(s, x, h)[0])
    if out is not None:
        assert np.array_equal(out, x[4:])
    for t in (0, 2):
        bad = x[:4].copy()
        bad[t, 0, 0] = -bad[t, 0, 0] if t == 0 else bad[t, 0, 0] + 1
        try:
            forecast(s, bad, LENGTH)
        except ValueError:
            continue
        raise AssertionError("Corruption escaped consistency test")
    return dict(
        tied_at_three=ties,
        tied_at_four=missing,
        held_words=0 if out is None else int(out.size),
        sha256=digest(x),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Enable execution checks")
    return dict(
        identical={str(level): distinguish(level) for level in (1, 2)},
        prediction={
            f"{level}-{seed}": whole(level, seed)
            for level in (0, 1, 2)
            for seed in (14130152, 14130153)
        },
    )


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
