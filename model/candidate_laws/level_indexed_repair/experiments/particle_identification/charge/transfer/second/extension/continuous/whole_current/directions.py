"""Classify bounded integer currents on every localized prefix of the calibrated 202 chart."""

from collections import Counter, defaultdict
from functools import cache
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CHART = run_path(str(HERE.parent / "bounds.py"))
BALL, DOORS, WORKING = (CHART[k] for k in ("ball", "contacts", "working"))
CENTER = {u: (1 if n == 1 else -1) for u, n in CHART["weights"].items()}


@cache
def left_behind(u, v):
    return BALL(u, 4) - BALL(v, 4)


def increment(book, k, n, modulo=False):
    new = book.get(k, 0) + n
    if modulo:
        new %= 3
    if new:
        book[k] = new
    else:
        book.pop(k, None)


def boundary_rows():
    """Record a site's local balance whenever the moving survey first leaves it."""
    rows = set()
    prefixes = 0
    for source, sign in CENTER.items():
        hands = {}
        ternary = {source: sign % 3}
        # The empty tuple is the separately calibrated launch, fixed at ±1.
        coefficients = defaultdict(dict)
        coefficients[source][()] = sign

        def visit(u):
            nonlocal prefixes
            prefixes += 1
            old = hands.get(u)
            for h in range(3) if old is None else (old,):
                v = DOORS(u)[h]
                if not WORKING(v):
                    continue
                amount = CENTER.get(v, 0)
                if amount:
                    increment(ternary, u, -amount, True)
                    increment(ternary, v, amount, True)
                if ternary.keys() <= BALL(v, 4):
                    if amount:
                        increment(coefficients[u], (u, v), -1)
                        increment(coefficients[v], (u, v), 1)
                    for j in left_behind(u, v):
                        if coefficients.get(j):
                            rows.add(tuple(sorted(coefficients[j].items())))
                    hands[u] = (h + 1) % 3
                    visit(v)
                    if amount:
                        increment(coefficients[u], (u, v), 1)
                        increment(coefficients[v], (u, v), -1)
                if amount:
                    increment(ternary, u, amount, True)
                    increment(ternary, v, -amount, True)
            if old is None:
                hands.pop(u, None)
            else:
                hands[u] = old

        visit(source)
    return rows, prefixes


def classify(rows):
    """Each ±1 delivery can keep its sign or become the opposite signed two."""
    neighbours = defaultdict(dict)
    for row in rows:
        row = dict(row)
        launch = row.pop((), 0)
        edges = sorted(row)
        coefficients = [row[k] * CENTER[k[1]] for k in edges]
        solutions = {
            bits
            for bits in product((0, 1), repeat=len(edges))
            if launch
            + sum(n * (1 - 3 * b) for n, b in zip(coefficients, bits, strict=True))
            == 0
        }
        assert len(edges) == 2
        e, f = edges
        same, opposite = {(0, 0), (1, 1)}, {(1, 0), (0, 1)}
        assert solutions in (same, opposite)
        parity = int(solutions == opposite)
        assert neighbours[e].setdefault(f, parity) == parity
        assert neighbours[f].setdefault(e, parity) == parity

    all_edges = {(u, v) for v in CENTER for u in DOORS(v) if WORKING(u)}
    assert neighbours.keys() <= all_edges
    bits, groups = {}, []
    for seed in sorted(all_edges):
        if seed in bits:
            continue
        bits[seed] = 0
        group, todo = [], [seed]
        while todo:
            e = todo.pop()
            group.append(e)
            for f, parity in neighbours.get(e, {}).items():
                predicted = bits[e] ^ parity
                if f not in bits:
                    bits[f] = predicted
                    todo.append(f)
                assert bits[f] == predicted
        # The complement gives the second legal assignment on this component.
        if sum(bits[e] for e in group) * 2 > len(group):
            for e in group:
                bits[e] ^= 1
        groups.append(group)
    relations = Counter(
        p for e, ns in neighbours.items() for f, p in ns.items() if e < f
    )
    assert relations == {0: 42, 1: 30}
    assert len(all_edges) == 105 and len(groups) == 33
    assert Counter(map(len, groups)) == {1: 3, 2: 6, 3: 12, 4: 6, 5: 6}
    assert sum(bits.values()) == 36
    return bits


def main():
    rows, prefixes = boundary_rows()
    assert prefixes == 3254979 and len(rows) == 72
    bits = classify(rows)
    toolkit = run_path(str(HERE / "read.py"))
    import json

    routes = json.loads((HERE / "routes.json").read_text())

    def amount(u, v):
        return CENTER.get(v, 0) * (1 - 3 * bits.get((u, v), 0))

    for route in routes:
        assert all(not loss for _, loss in toolkit["outside_integer"](route, amount))
    print("3,254,979 qualifying prefixes; 42 equal and 30 opposite constraints.")
    print("2^33 possible signed tables at the minimum maximum magnitude 2.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
