"""A sharp primary route, the substitution rate and a subsequent free clock."""

import json
from collections import Counter
from fractions import Fraction
from functools import cache

from ... import dynamics as d
from ... import sharp
from .panel import GUARD, HERE, A, C, F, H, T, X, read_panel

OUT = HERE / "custody.json"


def initials(homes):
    return {k: sharp.stock(r["row"][0], 2026120202, 0, k) for k, r in homes.items()}


def replay(homes, edges):
    """Check each sharp input, output and current in the recorded predecessor set."""
    word = initials(homes)
    for k, v in word.items():
        assert homes[k]["v"][0] == v
    transfers = []
    for a, b in edges:
        term = sharp.draw(word[a], word[b], 0, a, b, 2026120202, 0)
        for k, j, label, flux in (
            (a, b, term.left, term.flux),
            (b, a, term.right, -term.flux),
        ):
            row = homes[k]
            s = row["neighbors"].index(j)
            assert row["v"][2 + s] == word[k] and row["v"][5 + s] == label
            assert row["e"][s] == flux
        word[a], word[b] = term.left, term.right
        if (a, b) in ((H, T), (H, F)):
            transfers.append([a, b, term.flux])
    for k in GUARD:
        assert word[k] == homes[k]["v"][1]
    assert {j for j, rank in homes[F]["order"].items() if rank} == {H, A}
    assert {j for j, rank in homes[A]["order"].items() if rank} == {C, F}
    assert homes[F]["e"][homes[F]["neighbors"].index(A)] == 0
    return {
        "currents": transfers,
        "guard_C_A_F_H": [word[k] for k in GUARD],
        "early": d.LOADS[homes[H]["v"][2 + homes[H]["neighbors"].index(X)]],
        "appointment_F_A": [homes[k]["row"][22] for k in (F, A)],
    }


@cache
def branches(x, y):
    """Sharp weights in quarters. Strict orientations have distinct link records."""
    out = Counter()
    for t in d.write(x, y):
        mass = 4 * abs(t.amplitude) ** 2
        assert abs(mass - round(mass)) < 1e-13
        out[t.left, t.right] += round(mass)
    assert sum(out.values()) == 4
    return out


def fresh(homes, edges, colour):
    """Sum every history. Keep the one public incoming load at H's visit to X."""
    start = initials(homes)
    start[T] = colour
    idx = {k: i for i, k in enumerate(start)}
    states = {(tuple(start.values()), None): 1}
    for a, b in edges:
        i, j = idx[a], idx[b]
        new = Counter()
        for (word, early), count in states.items():
            if (a, b) == (H, X):
                early = d.LOADS[word[i]]
            for (x, y), weight in branches(word[i], word[j]).items():
                w = list(word)
                w[i], w[j] = x, y
                new[tuple(w), early] += count * weight
        states = new
    den = 4 ** len(edges)
    assert sum(states.values()) == den
    result = Counter()
    for (word, early), count in states.items():
        c, a, f, h = (word[idx[k]] for k in GUARD)
        if c == h == 6 and d.Q[a] == d.Q[f] == 1:
            result[early, f, a] += Fraction(count, den)
    return result


def reading(n, tag=1):
    """A fresh post-guard copy. No intermediate position or label question."""
    state = d.release(d.launch((tag, 2), (0,)), [(F, A)], n)
    law = d.distribution(state)
    assert all(link == (0,) for _, link in law)
    return sum(p for (word, _), p in law.items() if word[1] == tag)


def report():
    homes, edges, first = read_panel()
    return {
        "homes": len(homes),
        "contacts": len(edges),
        "shot_zero": replay(homes, edges),
        "first_versions": {str(k): t for k, t in first.items()},
        "fresh_by_launch_colour": {
            str(colour): [
                [early, f, a, str(prob)]
                for (early, f, a), prob in sorted(fresh(homes, edges, colour).items())
            ]
            for colour in (1, 3)
        },
        "columns": ["matched_releases", "tag_at_A_given_true_arrival"],
        "release": [[n, reading(n)] for n in (*range(9), 37, 1024, 1025, 1026)],
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
