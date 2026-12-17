"""Choose a pair by local contact order, then test custody without the colour seed."""

import json
from collections import Counter
from fractions import Fraction
from typing import NamedTuple

from ... import dynamics
from ..world.frames import admit, frames
from .panel import PANEL, ranks


class Route(NamedTuple):
    centre: int
    a: int
    f: int
    h: int
    t: int
    x: int


def select(order, versions):
    """No load, colour, electric or release outcome enters the choice."""
    (c,) = (k for k, v in versions.items() if v[0] == 0)
    a = order[c][-1][1]
    first, second = order[a]
    if first[1] != c:
        raise ValueError("Incoming centre contact is not first")
    f = second[1]
    first, second = order[f]
    if first[1] != a:
        raise ValueError("Incoming pair contact is not first")
    h = second[1]
    first, second, last = order[h]
    if last[1] != f:
        raise ValueError("Missing last delivery")
    return Route(c, a, f, h, first[1], second[1])


def predecessors(order, targets):
    """Recursively close under the local orders. Equal ranks on disjoint pairs commute."""
    seen = set()

    def before(i, limit):
        for r, j in order[i]:
            if r >= limit:
                break
            edge = r, min(i, j), max(i, j)
            if edge not in seen:
                if (r, i) not in order[j]:
                    raise ValueError("Unmatched appointment")
                seen.add(edge)
                before(j, r)

    for k in targets:
        before(k, 65536)
    return sorted(seen)


def records():
    raw = json.loads(PANEL.read_bytes())
    homes = {int(k): v for k, v in raw["homes"].items()}
    versions = dict(zip(homes, admit(homes), strict=True))
    shared, _ = frames()
    order = {}
    for k, row in homes.items():
        depth = ranks(bytes.fromhex(row["row24"]))
        order[k] = sorted(
            (r, n) for r, n in zip(depth, row["neighbors"], strict=True) if r
        )
        if len({r for r, n in order[k]}) != len(order[k]):
            raise ValueError("Ambiguous local order")
    loads = {k: shared[k]["load"] for k in homes}
    return order, versions, loads


# Positive names stand for inherited singles, irrespective of their hidden label.
DOUBLE = -1
STRICT = -2


def load(v):
    return 2 if v == DOUBLE else int(v != 0)


def turns(x, y):
    """Two equally weighted choices. Unused bits are padded."""
    if load(x) == load(y):
        return (x, y), (x, y)
    if abs(load(x) - load(y)) == 2:
        return (STRICT, STRICT), (STRICT, STRICT)
    return (x, y), (y, x)


def audit(path, edges, loads):
    """Auxiliary ancestry test. Selection never reads the ancestry indices."""
    c, a, f, h, t, x = path
    ix = {name: j for j, name in enumerate(loads)}
    start = tuple((0, name, DOUBLE)[v] for name, v in loads.items())
    states = {(start, None): 1}
    for _, left, right in edges:
        i, j = ix[left], ix[right]
        after = Counter()
        for (w, early), n in states.items():
            if {left, right} == {h, t} and w[ix[t]] != t:
                raise ValueError("T lacks prior custody")
            if {left, right} == {h, x}:
                early = load(w[ix[h]])
            for u, v in turns(w[i], w[j]):
                z = list(w)
                z[i], z[j] = u, v
                after[tuple(z), early] += n
        states = after
    den = 1 << len(edges)
    assert sum(states.values()) == den
    hits = Counter()
    for (w, early), n in states.items():
        if tuple(load(w[ix[k]]) for k in (c, a, f, h)) == (2, 1, 1, 2):
            hits[early, w[ix[f]], w[ix[a]]] += Fraction(n, den)
    return hits


def change(path, partner, source, n, copy_first=False):
    """A compares with its own entering colour. No readout at F is required."""
    if dynamics.Q[partner] != 1 or dynamics.Q[source] != 1 or n < int(copy_first):
        raise ValueError("Need two positive singles and an available visit")
    edge = [(path.f, path.a)]
    pair = (source, partner) if path.f < path.a else (partner, source)
    a = int(path.f < path.a)
    state = dynamics.launch(pair, (0,))
    if copy_first:
        state = dynamics.release(state, edge, 1)
        state = {(w, e, ((w[a] == partner),)): z for (w, e, _), z in state.items()}
    law = dynamics.distribution(dynamics.release(state, edge, n - int(copy_first)))
    return sum(p for (w, _), p in law.items() if w[a] != partner)


def calibrate(r1, r2, *, guard=1):
    """Infer transfer, visible weight and two held rates from exact all-start rates."""
    if not 0 <= guard <= 1:
        raise ValueError("Invalid guard probability")
    if r1 <= 0 or not 0 <= r2 < 4 * r1:
        raise ValueError("Blind or incompatible first readings")
    transfer = 1 - r2 / (4 * r1)
    visible = r1 / transfer
    if visible > guard:
        raise ValueError("Excess visible weight")
    return transfer, visible, (r2 - r1) ** 2 / r1, r2 * (r2 / r1 - 2) ** 2


def report():
    order, versions, loads = records()
    path = select(order, versions)
    edges = predecessors(order, path[:4])
    hits = audit(path, edges, loads)
    assert {key for key in hits if key[0]} == {(1, path.t, path.a)}
    good = hits[1, path.t, path.a]

    # Supplied blind mixture of sharp positive preparations, same stock at A.
    def rate(n, copy=False):
        return (
            float(good)
            * (change(path, 2, 1, n, copy) + change(path, 2, 2, n, copy))
            / 2
        )

    readings = [rate(j) for j in range(5)]
    return {
        "route": path._asdict(),
        "predecessors": len(edges),
        "no_terminal_pattern": str(1 - sum(hits.values())),
        "early_load_F_origin_A_origin_rate": [
            [s, i if i != STRICT else "strict", j, str(p)]
            for (s, i, j), p in sorted(hits.items())
        ],
        "blind_half_example": {
            "all_starts_A_changed": [round(x, 12) for x in readings],
            "inferred_transfer_weight_and_held_rates": [
                round(x, 12) for x in calibrate(*readings[1:3], guard=good)
            ],
            "copied_at_one_read_at_two": round(rate(2, True), 12),
        },
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
