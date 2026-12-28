"""Cross-check exterior immunity by enumerating settled hands and vacancies."""

from collections import Counter
from itertools import product


def pay(start, doors, u):
    # A single active unit moves until it reaches a hole or a collector.
    state = list(start)
    while u is not None:
        if state[u] < 3:
            state[u] += 3
            break
        k = state[u] - 3
        state[u] = 3 + (k + 1) % 3
        u = doors[u][k]
    return tuple(state)


def exhaustive(doors, modulus, q):
    # Only node zero is exterior. Its repeated grant is a deterministic map.
    # States in one undirected component have the same eventual cycle.
    classes = {}
    cycles = 0
    for start in product(range(6), repeat=len(doors)):
        trail = set()
        u = start
        while u not in classes and u not in trail:
            trail.add(u)
            u = pay(u, doors, 0)
        if u not in classes:
            cycles += 1
        label = classes.get(u, cycles)
        for t in trail:
            classes[t] = label
    partitions = {}
    for state, index in classes.items():
        value = 0
        for u, digit in enumerate(state):
            resident, hand = divmod(digit, 3)
            value += q[u] * resident
            for v in doors[u][:hand]:
                value += q[u] - (0 if v is None else q[v])
        assert partitions.setdefault(value % modulus, index) == index
    assert len(set(classes.values())) == len(partitions) == modulus
    print(len(classes), "settled preparations, class sizes", sorted(Counter(classes.values()).values()))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    sink = None
    exhaustive([(1, sink, sink), (0, sink, sink)], 1, [0, 0])
    exhaustive([(1, 2, sink), (0, sink, sink), (0, sink, sink)], 3, [0, 1, -1])
    exhaustive(
        [(1, 2, sink), (0, 3, sink), (0, 4, sink), (1, sink, sink), (2, sink, sink)],
        8, [0, 3, -3, 1, -1],
    )
