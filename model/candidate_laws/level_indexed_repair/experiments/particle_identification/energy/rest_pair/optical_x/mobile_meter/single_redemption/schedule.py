"""Two ordinary funding sources give a complete signed-detector survey."""

from collections import Counter
from functools import cache
from itertools import accumulate, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CHART = run_path(str(HERE.parent / "chart.py"))
WORKERS, OUT = CHART["REMOTE"], CHART["OUT"]
T, Z = 33363973, 33358343
WARM, BLOCK = 49, 822


def schedule(warm=WARM):
    """Physical donor for each inquiry AFTER the initial loading closure, slot 0."""
    block = (T,) * BLOCK
    return (T,) * warm + block + (Z,) + block + (Z,) + block


def scored(warm=WARM):
    """Slot numbers of the scored closing receipts, counting loading as zero."""
    return tuple(t for t, donor in enumerate(schedule(warm), 1)
                 if t > warm and donor == T)


@cache
def certify():
    # Index all 3^8 openings exactly, with the declared detector port order.
    doors = [CHART["PEERS"](u) for u in WORKERS]
    def address(v):
        return WORKERS.index(v) if v in WORKERS else -1 - OUT.index(v)
    edges = [[address(v) for v in row] for row in doors]
    reached = set()
    for _ in WORKERS:
        reached.update(i for i, row in enumerate(edges) if any(j < 0 or j in reached for j in row))
    assert len(reached) == len(WORKERS)

    states = list(product(range(3), repeat=len(WORKERS)))
    index = {h: i for i, h in enumerate(states)}
    def drop(hands, u):
        hand = list(hands)
        while u >= 0:
            k = hand[u]
            hand[u] = (k + 1) % 3
            u = edges[u][k]
        return index[tuple(hand)], OUT[-1 - u]

    landing = {}
    payment = {}
    for i, site in enumerate(WORKERS):
        pairs = [drop(h, i) for h in states]
        landing[site], payment[site] = zip(*pairs, strict=True)

    # A tree opening has no working cycle of last-used ports.
    recurrent = {index[h] for h in CHART["phases"]()}
    assert len(recurrent) == 2466
    orbit = set(index.values())
    for _ in range(WARM):
        assert not orbit <= recurrent
        orbit = {landing[T][a] for a in orbit}
    assert orbit == recurrent
    counts = {}
    lengths = {}
    for u in WORKERS:
        f = landing[u]
        assert {f[a] for a in recurrent} == recurrent
        remaining = set(recurrent)
        cycles = []
        while remaining:
            origin = next(iter(remaining))
            a, cycle = origin, set()
            while a in remaining:
                cycle.add(a)
                remaining.remove(a)
                a = f[a]
            assert a == origin
            cycles.append(cycle)
        lengths[u] = tuple(map(len, cycles))
        if u == T:
            t_cycles = cycles
        counts[u] = Counter(payment[u][a] for a in recurrent)
        # Conservation for every start and every ordinary individual deposit,
        # including where a clock and a deposit must be interchanged.
        for drive in (T, Z):
            g = landing[drive]
            for a in range(len(states)):
                assert f[g[a]] == g[f[a]]
                assert sorted((payment[u][g[a]], payment[drive][a])) == sorted(
                    (payment[drive][f[a]], payment[u][a]))

    assert all(len(set(x)) == 1 for x in lengths.values())
    orders = tuple(lengths[u][0] for u in WORKERS)
    assert orders == (274, 137, 822, 822, 822, 274, 411, 274)
    assert len(t_cycles) == 3
    # The same Z deposit sends every member of one T cycle to the same next
    # cycle. The induced map is a three-cycle regardless of the initial hand.
    permutation = [t_cycles.index({landing[Z][a] for a in c}) for c in t_cycles]
    assert sorted(permutation) == [0, 1, 2] and all(p != i for i, p in enumerate(permutation))
    # A P or Y deposit preserves each of the 274-state cycles of three T
    # inquiries. This allows a shorter equal-weight readout for these sources.
    for u, advance in ((CHART["P"], 315), (CHART["Y"], 105)):
        transfer = list(range(len(states)))
        for _ in range(advance):
            transfer = [landing[T][a] for a in transfer]
        assert all(landing[u][a] == transfer[a] for a in recurrent)
    slots = scored()
    assert len(slots) == 2466 and len(schedule()) == 2517
    for cycle in t_cycles:
        a = min(cycle)
        seen = []
        for t, v in enumerate(schedule(0), 1):
            a = landing[v][a]
            if v == T:
                seen.append(a)
        assert len(seen) == len(set(seen)) and set(seen) == recurrent

    # For each physical outlet independently, obtain its harmonic numerator
    # from the finite payments and test the full hand potential in integer units.
    for v in OUT:
        gain = {u: counts[u][v] for u in WORKERS}
        gain[v] = len(recurrent)
        steps = [tuple(accumulate((gain[u] - gain.get(dest, 0) for dest in row), initial=0))
                 for u, row in zip(WORKERS, doors, strict=True)]
        assert all(step[-1] == 0 for step in steps)
        potential = [sum(step[k] for step, k in zip(steps, h, strict=True)) for h in states]
        for u in WORKERS:
            for a, b in enumerate(landing[u]):
                assert gain[u] + potential[a] - potential[b] == len(recurrent) * (payment[u][a] == v)
    return counts, orders


if __name__ == "__main__":
    assert __debug__
    counts, orders = certify()
    print("Single-source cycle lengths in worker order", orders)
    print("Warmup, two Z admissions, scored T slots:", WARM, schedule().count(Z), len(scored()))
    for name in ("P", "Y", "Z"):
        u = {"P": CHART["P"], "Y": CHART["Y"], "Z": Z}[name]
        print(name, [counts[u][v] for v in OUT])
