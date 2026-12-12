"""Separated sharp stars. Exact trial energy, channel bound and full native columns."""

import argparse
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations, product
import json
from pathlib import Path

from model.candidate_laws.reciprocal_seam.electric import swap_term

from .. import band

c = band.c
HERE = Path(__file__).resolve().parent


def opening(center):
    """One complete shell of vacancy exits from the four canonical openings."""
    window = {}
    for i in range(4):
        star = c.canonical(center, i)[0]
        w = 4 if i else 5
        window[star] = 34 * w
        for a, b in c.moves(frozenset(star[0])):
            image = band.step(star, a, b)
            assert image not in window
            window[image] = w
    assert len(window) == 28
    return window


def merge(*stars):
    stocks, field = {}, {}
    for (lower, *colors), links in stars:
        occupied = {lower: 5, **dict.fromkeys(colors, 1)}
        assert not stocks.keys() & occupied.keys()
        assert not field.keys() & dict(links).keys()
        stocks.update(occupied)
        field.update(links)
    return tuple(sorted(stocks.items())), tuple(sorted(field.items()))


def column(state, mismatch=8):
    """All matrix elements of 18 H, retaining every outbound electric write.

    A common colour stands for the permutation-symmetric factor.
    """
    stocks, field = map(dict, state)
    edges = {tuple(sorted((a, b))) for a in stocks for b in c.around(a)}
    terms = Counter()
    terms[state] = sum(k * k for k in field.values())
    for a, b in edges:
        x, y = stocks.get(a, 0), stocks.get(b, 0)
        if x == y:
            continue
        terms[state] += 9 + 18 * mismatch * ((x == 0) != (y == 0))
        t = swap_term(x, y, field.get((a, b), 0))
        after, electric = stocks.copy(), field.copy()
        after[a], after[b], electric[a, b] = t.left, t.right, t.flux
        label = tuple(
            tuple(sorted((k, v) for k, v in table.items() if v))
            for table in (after, electric)
        )
        terms[label] -= 9
    return terms


def single_column(state):
    (lower, *colors), links = state
    exits = c.moves(frozenset(state[0]))
    internal = [(lower, b) for b in c.around(lower) if b in colors]
    out = Counter(
        {state: sum(k * k for _, k in links) + 153 * len(exits) + 9 * len(internal)}
    )
    for a, b in (*exits, *internal):
        out[band.step(state, a, b)] -= 9
    return out


def trial():
    pocket = opening(c.A)
    action = 0
    for s, v in pocket.items():
        h = single_column(s)
        assert column(merge(s)) == {merge(a): k for a, k in h.items()}
        action += v * sum(pocket.get(t, 0) * k for t, k in h.items())
    return Q(action, 18 * sum(x * x for x in pocket.values()))


def separated(center):
    left = {s: single_column(s) for s in opening(c.A)}
    right = {s: single_column(s) for s in opening(center)}
    n = entries = 0
    for a, ha in left.items():
        for b, hb in right.items():
            free = Counter({merge(v, b): k for v, k in ha.items()})
            free.update({merge(a, w): k for w, k in hb.items()})
            pair = column(merge(a, b))
            assert pair == free
            n += 1
            entries += len(pair)
    return dict(center=center, columns=n, entries=entries)


def rgb_basis(*stars):
    """All independent colour orders, prior to any local exchanges."""
    stocks, links = merge(*stars)
    for orders in product(permutations((1, 2, 3)), repeat=len(stars)):
        explicit = dict(stocks)
        for ((_, *colors), _), order in zip(stars, orders, strict=True):
            explicit.update(zip(colors, order, strict=True))
        yield tuple(sorted(explicit.items())), links


def contact(mismatch):
    a, b = (c.canonical(v, 0)[0] for v in (c.A, (1, 1, 0)))

    def work(*states):
        inputs = set(rgb_basis(*states))
        energy = sum(
            h for u in inputs for v, h in column(u, mismatch).items() if v in inputs
        )
        return Q(energy, 18 * len(inputs))

    return work(a, b) - work(a) - work(b)


def release(r):
    """Measure right centroid acceleration from complete columns, in pitches."""
    left, right = opening(c.A), opening((0, r, 0))
    weight = {merge(a, b): u * v for a, u in left.items() for b, v in right.items()}
    norm = sum(v * v for v in weight.values())

    def positions(state):
        xs = [0, 0]
        for (s, i, j), _ in state[0]:
            xs[int(2 * i >= r)] += 2 * i + j + s
        return xs  # X_A and X_B times eight

    def separation(state):
        x, y = positions(state)
        return y - x

    hpsi, hxpsi = Counter(), Counter()
    impulse = 0
    sensitivity = Q(0)
    for state, v in weight.items():
        x = positions(state)[1]
        for out, k in column(state).items():
            hpsi[out] += k * v
            hxpsi[out] += k * v * x
            if out in weight and out != state:
                dx = positions(out)[1] - x
                w = k * v * weight[out]
                impulse -= w * dx**2
                sensitivity += (
                    w * dx * (Q(1, separation(state)) - Q(1, separation(out)))
                )
    raw = sum(v * (positions(state)[1] * v - hxpsi[state]) for state, v in hpsi.items())
    curvature = Q(impulse, 18 * 64 * norm)
    applied = sensitivity / (18 * norm)
    return dict(
        acceleration=str(Q(2 * raw, 18**2 * 8 * norm)),
        curvature=str(curvature),
        added_price_acceleration=str(applied),
        added_price_scaled=float(-(r**2) * applied / curvature),
    )


def estimate(r, radius=2):
    d = r // 2 - 2 - radius
    assert d > 1
    return 24 * (1 + Q(12 * 100, 7)) * 12 * Q(200, 3) * Q(10, 11) ** (d - 1)


def data():
    top = trial()
    pinch = Q(51481, 1000) - top - Q(6 * 10, 8 * 24**2) - Q(1, 200)
    a = Q(11, 10)
    weighted = Q(7, 100) - 12 * ((a + 1 / a) / 2 - 1)
    assert pinch > Q(7, 100) and weighted > Q(3, 200)
    return dict(
        trial=str(top),
        gap_lower_bound=str(pinch),
        weighted_lower_bound=str(weighted),
        separated=[separated(v) for v in ((0, 8, 0), (1, 7, -9))],
        centroid={str(r): release(r) for r in (8, 13, 23)},
        contact_per_mismatch={str(k): str(contact(k)) for k in (8, 0, -8)},
        channel_bound={
            str(r): dict(
                column=float(estimate(r)), adjacent=float(estimate(r) + estimate(r + 1))
            )
            for r in (512, 768, 1024, 2048)
        },
    )


if __name__ == "__main__":
    arg = argparse.ArgumentParser()
    arg.add_argument("--verify", action="store_true")
    raw = json.dumps(data(), indent=2, allow_nan=False) + "\n"
    if arg.parse_args().verify:
        assert raw == (HERE / "readings.json").read_text()
        print(
            "Verified native two-star columns, contact work, trial and channel bounds."
        )
    else:
        print(raw, end="")
