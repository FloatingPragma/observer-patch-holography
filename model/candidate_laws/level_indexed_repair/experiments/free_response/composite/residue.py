"""Exact local integer exclusions after both grants reach the fixed aperture."""

from collections import Counter
from itertools import permutations
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
lab = runpy.run_path(str(HERE / "together.py"))
study, design = lab["study"], lab["design"]
contacts, working, stock = (lab[s] for s in ("contacts", "working", "stock"))
ball = study["ball"]


def constraints(d, radius, ready, grants, past, held=None, changed=()):
    """No bound on traffic. Edges reaching exterior workers can carry either flow."""
    distance = {u: n for n in reversed(range(radius + 1)) for u in ball(d, n)}
    labels = {}
    held = {} if held is None else held
    for u in distance:
        ring = contacts(u)
        priced = [v for v in ring if v in stock]
        assert sum(stock.get(v, 0) for v in ring) % 3 == 0
        assert u not in stock or not priced
        for v in ring:
            if u not in changed and u in stock and not held.get(u, 0):
                # A full turn must pay all doors. A collector prevents any turn.
                labels[u, v] = (u, ring[0]) if all(map(working, ring)) else None
            elif not working(v):
                labels[u, v] = None
            elif u not in changed and v in stock:
                labels[u, v] = (u, priced[0])
            else:
                labels[u, v] = (u, v)
    ids, inequalities = {}, []

    def index(u, v):
        key = labels.get((u, v), (u, v) if working(u) else None)
        return None if key is None else ids.setdefault(key, len(ids))

    def at_most(terms, rhs):
        row = Counter()
        for i, multiplier in terms:
            if i is not None:
                row[i] += multiplier
        items = [(i, n) for i, n in row.items() if n]
        if items or rhs < 0:
            inequalities.append((items, rhs))

    for u in sorted(distance):
        ring = contacts(u)
        costs = [index(u, v) for v in ring]
        net = [(i, 1) for i in costs] + [(index(v, u), -1) for v in ring]
        excess = grants.count(u) - held.get(u, 0)
        at_most(net, excess)
        at_most([(i, -n) for i, n in net], -excess)
        if u in ready:
            start = ring.index(ready[u])
            costs = costs[start:] + costs[:start]
        for i, j in permutations(range(3), 2):
            # A later door cannot have more payments than an earlier one.
            at_most([(costs[i], 1), (costs[j], -1)], int(u not in ready or i < j))
        for v in ring:
            if past[u, v]:
                at_most([(index(u, v), -1)], -past[u, v])

    # Split only on counts near priced sites. A remaining tie is inconclusive.
    keys = list(ids)
    focus = [i for i, (u, v) in enumerate(keys) if u in distance and
             (u in stock or any(x in stock for x in contacts(u)))]
    focus.sort(key=lambda i: (distance[keys[i][0]], keys[i][1] not in stock))
    return inequalities, focus, ids


def tighten(rows, bounds):
    """Integer interval propagation. None denotes an unbounded upper end."""
    changed = True
    while changed:
        changed = False
        for row, rhs in rows:
            open_ends = [i for i, a in row if a < 0 and bounds[i][1] is None]
            if len(open_ends) > 1:
                continue
            least = sum(a * bounds[i][a < 0] for i, a in row if i not in open_ends)
            if not open_ends and least > rhs:
                return False
            for i, a in row:
                if open_ends and i != open_ends[0]:
                    continue
                lo, hi = bounds[i]
                if a > 0:
                    upper = lo + (rhs - least) // a
                    if hi is None or upper < hi:
                        bounds[i] = lo, upper
                        changed = True
                else:
                    # Ceil the lower bound obtained by dividing by a negative.
                    lower = (hi or 0) - (least - rhs) // a
                    if lower > lo:
                        bounds[i] = lower, hi
                        changed = True
    return True


def excluded(rows, focus, bounds):
    if not tighten(rows, bounds):
        return True
    for i in focus:
        lo, hi = bounds[i]
        if hi is not None and lo < hi:
            for n in range(lo, hi + 1):
                child = bounds.copy()
                child[i] = n, n
                if not excluded(rows, focus, child):
                    return False
            return True
    return False


def check_chart(names, edges):
    """Verify the teeth facing the collector used in the short proof."""
    d, p, q, t = (names[design[s]] for s in ("D", "P", "Q", "T"))
    assert set(contacts(d)) == {p, q, t}
    assert all(stock[u] == 2 for u in (p, q, t))
    assert all(stock[names[u]] == 1 for u in (32674364, 32676938))
    a, = set(contacts(p)) - edges.keys()
    b, = set(contacts(t)) - edges.keys()
    g, = set(contacts(a)) & set(contacts(b))
    assert stock[g] == 1 and not all(map(working, contacts(g)))
    assert a != b and g in ball(d, 3)


def verify():
    data = study["book"](HERE / "aperture.json.gz")
    checked = Counter()
    for key, names, edges in design["mounts"]():
        d = names[design["D"]]
        if d not in lab["POSITIVE"]:
            continue
        check_chart(names, edges)
        for priority, roster in enumerate(data["rosters"]):
            raw = data["data"][f"{key}/{priority}"]
            for label, radius in (("SPLIT", 3), ("DOUBLE", 4), ("DOUBLE", 6)):
                case = raw[label]
                grants = case["grants"]
                assert grants == [names[i] for i in design[label]]
                cuts, logs = study["charged_cuts"]([case], edges, roster)
                (past, delta), = lab["meetings"](logs, roster, d, grants)
                assert delta.keys() <= ball(d, 2)
                # Only the four-contact test fixes as yet unused opening doors.
                first = {u: contacts(u)[next(c for c in logs[u] if c < 3)] for u, _ in past}
                assert first.items() <= edges.items()
                ready = edges if radius == 4 else first
                rows, focus, ids = constraints(d, radius, ready, grants, past)
                assert excluded(rows, focus, [(0, None)] * len(ids))
                checked[label, radius] += 1
                # Positive controls. Account for the measured remaining work and
                # free every station which actually retains a signed reading.
                start, = [j for j, cut in enumerate(cuts) if cut[0] == {d: 2}]
                assert cuts[start][2] == past
                assert all(len(changed.keys() & ball(d, 2)) >= 3 for _, changed, *_ in cuts[start:])
                assert not cuts[-1][0]
                first_loss = next(j for j, cut in enumerate(cuts[start:])
                                  if sum(cut[0].values()) < 2)
                assert first_loss == (9 if label == "SPLIT" else 2)
                for held, changed, paid, *_ in cuts[start:]:
                    if sum(held.values()) < 2:
                        break
                    rows, _, ids = constraints(d, radius, ready, grants, past, held, changed)
                    pins = [(paid[edge], paid[edge]) for edge in ids]
                    assert tighten(rows, pins)
                    checked["controls"] += 1
    return dict(checked)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(verify())
