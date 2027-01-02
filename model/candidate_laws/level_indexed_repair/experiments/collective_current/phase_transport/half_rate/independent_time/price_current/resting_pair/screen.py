"""Reproduce the exploratory selection in SECOND_PLAN.md, first mounting only.

Run with the project's Python and -IB. Service indices bound the search.
Only the second pass reads the oriented currents on U's own P and S groups.
Neither the paid preparations nor their outcomes are input to this search.
"""

from collections import Counter
from dataclasses import replace
from functools import cache
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parents[1] / "passive_run.py"))
L = run_path(str(HERE.parent / "check.py"))
U, P, S, C = (L["LOOPS"][k] for k in ("U", "PAYER", "S", "C"))
GROUPS = {"1010" * 3: 0, "1100" * 3: 1, "0011" * 3: -1, "0101" * 3: 2}
RAW = {
    ((1, 1), (-1, -1)) * 6: 0,
    ((1, 0), (0, 1), (-1, 0), (0, -1)) * 3: 1,
    ((-1, 0), (0, -1), (1, 0), (0, 1)) * 3: -1,
    ((-1, 0), (1, 0)) * 6: 2,
}


def project(network, nodes, stock, hand):
    """One release per column. Discard priority, tags and the order of credits."""
    near, sink = network.near, network.sink
    # No site can pay a peer serving in the same pass. Each payer can reach
    # U at most once. Read that door directly before updating the hands.
    j, door = np.where(near[:sink] == nodes[U])
    assert sorted(j) == sorted(nodes[v] for v in (P, S, C))
    assert np.all(j % 2 == 1)
    targets = np.array([nodes[v] for v in (P, S, C)])
    incoming = dict(zip(j, door, strict=True))
    doors = np.array([incoming[k] for k in targets])[:, None]
    valid = np.ones(stock.shape[1], dtype=bool)
    word = []
    for service in range(40):
        parity = service % 2
        active = slice(parity, sink, 2)
        pay = np.clip(stock[active] - 1, 0, 3)
        if parity:
            p, s, c = (doors - hand[targets]) % 3 < pay[targets // 2]
            valid &= (p & ~s) if service % 4 == 1 else (s & ~p)
            if service >= 17:  # U groups 9 to 20, inclusive
                word.append(c)
        stock[active] -= pay
        rows, cols = np.nonzero(pay)
        for offset in range(3):
            if offset:
                again = pay[rows, cols] > offset
                rows, cols = rows[again], cols[again]
            src = 2 * rows + parity
            dst = near[src, (hand[src, cols] + offset) % 3]
            np.add.at(stock, (dst, cols), 1)
        hand[active] = (hand[active] + pay) % 3
    return [
        GROUPS.get("".join("1" if c else "0" for c in bits)) if ok else None
        for ok, bits in zip(valid, zip(*word, strict=True), strict=True)
    ]


def main():
    base, nodes, units, shifts, _ = R["prepare"](202, False)
    sites = sorted(nodes)
    assert len(sites) == 166
    net = base.a
    edges = net.near[: net.sink]
    assert np.all((edges == net.sink) | (edges % 2 != np.arange(net.sink)[:, None] % 2))
    starts = [
        R["FULL"]["launch"](
            base,
            nodes,
            units,
            amounts,
            [(x + y) % 3 for x, y in zip(doors, shifts, strict=True)],
        ).a
        for amounts, doors in R["openings"]()
    ]
    baseline = project(
        net,
        nodes,
        np.column_stack([a.stock for a in starts]),
        np.column_stack([a.hand for a in starts]),
    )
    assert len(baseline) == 96 and None not in baseline
    slow = [i for i, phase in enumerate(baseline) if abs(phase) == 1]
    assert slow == [1, 12, 54, 71, 84]

    def classify(i, changes):
        a = starts[i]
        stock = np.repeat(a.stock[:, None], len(changes), axis=1)
        hand = np.repeat(a.hand[:, None], len(changes), axis=1)
        for col, (minus, plus) in enumerate(changes):
            if minus is not None:
                stock[nodes[minus], col] -= 1
            if plus is not None:
                stock[nodes[plus], col] += 1
        assert stock.min() >= 0
        return project(net, nodes, stock, hand)

    candidates = []
    for i in slow:
        removed = classify(i, [(v, None) for v in sites])
        added = classify(i, [(None, v) for v in sites])
        left = [v for v, g in zip(sites, removed, strict=True) if g == 0]
        right = [v for v, g in zip(sites, added, strict=True) if g == 2]
        swaps = [(a, b) for a, b in product(left, right) if a != b]
        keep = [
            (i, a, b)
            for (a, b), g in zip(swaps, classify(i, swaps), strict=True)
            if g in (1, -1)
        ]
        print(
            i,
            "minus, plus, distinct swaps, retained",
            len(left),
            len(right),
            len(swaps),
            len(keep),
        )
        candidates.extend(keep)
    assert Counter(i for i, _, _ in candidates) == {
        1: 28,
        12: 28,
        54: 45,
        71: 45,
        84: 45,
    }
    # All triples from the exploratory list, sorted by opening and station
    # addresses. Matching the totals alone would miss changed selections.
    lines = "".join(f"{i} {a} {b}\n" for i, a, b in sorted(candidates))
    assert (
        sha256(lines.encode()).hexdigest()
        == "04ee2479ec973a6016436022c4fe8079ccdfc0acf87fa98ac4e274aab20275ba"
    )

    @cache
    def native(i, minus=None, plus=None):
        a = starts[i]
        stock = a.stock.copy()
        if minus is not None:
            stock[nodes[minus]] -= 1
        if plus is not None:
            stock[nodes[plus]] += 1
        bank = type(base)(replace(a, stock=stock, sources=[], mask=0 * a.mask))
        bank.advance(limit=55)
        books = {v: bank.words(j).tobytes() for v, j in nodes.items()}
        # Compare both signed entries at every group from P5 through S10.
        return RAW.get(L["currents"](202, 0, books)[:12])

    assert all(native(i) == baseline[i] for i in slow)
    hits = []
    for i, a, b in candidates:
        if native(i, plus=b) != 2 or native(i, minus=a) != 0:
            continue
        if native(i, a, b) in (1, -1):
            hits.append((i, a, b))
    print("Raw currents", len(hits), "of", len(candidates), hits)
    assert hits == list(product((54, 71, 84), (64784, 65255), (65248,)))
    separated = [(i, a, b) for i, a, b in hits if nodes[b] not in edges[nodes[a]]]
    print("Nonadjacent", separated)
    assert separated == [(i, 64784, 65248) for i in (54, 71, 84)]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
