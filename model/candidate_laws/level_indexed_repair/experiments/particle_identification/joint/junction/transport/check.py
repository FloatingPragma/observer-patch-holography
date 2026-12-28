"""Recover the physical chart and run the complete fourteen-payment comparison."""

from collections import Counter
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
CHARGE = HERE.parents[2] / "charge"
native = runpy.run_path(str(CHARGE / "neighbourhood/check.py"))
contacts, working, calibrate = (native[k] for k in ("contacts", "working", "calibrate"))


def follow(source, weights, doors):
    """Try each first door and preserve its cyclic order on every return."""
    ready = [-1] * len(doors)
    signed = [0] * len(doors)
    sign = signed[source] = weights[source]
    prefixes = absorbed = complete = local = 0

    def visit(u, depth, nonzero):
        nonlocal prefixes, absorbed, complete, local
        prefixes += 1
        if u != source and signed[u] == sign:
            complete += nonzero == 1
            local += depth == 2 and nonzero > 1
        if depth == 14:
            return
        previous = ready[u]
        for side in range(3) if previous < 0 else (previous,):
            v = doors[u][side]
            assert v != -2, "The chart ends inside the search horizon"
            if v == -1:
                absorbed += 1
                continue
            ready[u] = (side + 1) % 3
            old_u, old_v = signed[u], signed[v]
            weight = weights[v]
            signed[u] = (old_u - weight) % 3
            signed[v] = (old_v + weight) % 3
            change = (signed[u] != 0) + (signed[v] != 0) - (old_u != 0) - (old_v != 0)
            visit(v, depth + 1, nonzero + change)
            signed[u], signed[v] = old_u, old_v
        ready[u] = previous

    visit(source, 0, 1)
    assert signed[source] == sign and sum(x != 0 for x in signed) == 1
    return prefixes, absorbed, complete, local


def main():
    weights, _ = calibrate(
        json.loads(gzip.decompress((CHARGE / "books.json.gz").read_bytes()))
    )
    assert Counter(weights.values()) == {1: 18, 2: 18}
    blocked = {(s, v) for s in weights for v in contacts(s) if not working(v)}
    assert blocked == {(32676932, 32677315), (33358340, 33358365), (33360932, 33360935)}
    assert all(weights[s] == 1 for s, v in blocked)
    assert all(not weights.get(v, 0) for s in weights for v in contacts(s))

    controls = 0
    for s, sign in weights.items():
        for j in contacts(s):
            if not working(j) or any(weights.get(v, 0) != sign for v in contacts(j)):
                continue
            # Two unspent orientations realize S -> J -> W. At W the local
            # reading equals the original sign while J and S both still read.
            for w in set(contacts(j)) - {s}:
                values = Counter({s: sign})
                for u, v in ((s, j), (j, w)):
                    values[u] -= weights.get(v, 0)
                    values[v] += weights.get(v, 0)
                assert {u: n % 3 for u, n in values.items() if n % 3} == {
                    s: sign,
                    j: -sign % 3,
                    w: sign,
                }
                controls += 1
    assert controls == 42

    region = set(weights)
    frontier = region.copy()
    for _ in range(14):
        frontier = {v for u in frontier for v in contacts(u) if working(v)} - region
        region.update(frontier)
    order = sorted(region)
    index = {u: i for i, u in enumerate(order)}
    doors = [
        [index.get(v, -2) if working(v) else -1 for v in contacts(u)] for u in order
    ]
    signs = [weights.get(u, 0) for u in order]
    counts = [follow(index[s], signs, doors) for s in weights]
    starts = len(counts)
    paths, absorbed, whole, local = map(sum, zip(*counts, strict=True))
    assert (starts, paths, absorbed, whole, local) == (36, 9065110, 24429, 0, controls)
    print(
        f"{starts} signed origins; {paths:,} working prefixes through fourteen payments."
    )
    print(
        f"{absorbed:,} further prefixes end in a collector. {whole} clean joint relocations."
    )
    print(
        f"{local} two-payment local-sign controls. Three collector-adjacent origins verified."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
