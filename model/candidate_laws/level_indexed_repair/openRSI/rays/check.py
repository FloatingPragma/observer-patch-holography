"""Verify minimum numbers of internal vertices for six entropy rays, using integers."""

from itertools import combinations
from pathlib import Path
import json

TERMINALS = "ABCDEFO"


def ids(mask):
    while mask:
        x = mask & -mask
        yield x.bit_length() - 1
        mask -= x


def upper(row, h):
    graph = row["graph"]
    interior = sorted({u for e in graph for u in e[:2] if isinstance(u, int)})
    labels = list(TERMINALS) + interior
    edges = [(labels.index(a), labels.index(b), w) for a, b, w in graph]
    assert all(i != j and type(w) is int and w > 0 for i, j, w in edges)
    # Cost of every division, including all possible internal choices.
    exact = [
        sum(w for i, j, w in edges if ((m >> i) ^ (m >> j)) & 1)
        for m in range(1 << len(labels))
    ]
    assert all(min(exact[i::128]) == x for i, x in enumerate(h))
    return len(interior)


def host(row, h):
    special = []
    for size in (2, 3):
        for c in combinations(range(7), size):
            mask = sum(1 << t for t in c)
            if h[mask] != sum(h[1 << t] for t in c):
                assert size == 3 and h[mask] < sum(h[1 << t] for t in c)
                special.append(mask)
    allowed = [
        s
        for s in range(1 << len(special))
        if all(special[i] & special[j] for i, j in combinations(ids(s), 2))
    ]
    # The first seven vertices are terminals. The rest are hypothetical signatures.
    n = 7 + len(allowed)
    full = (1 << n) - 1
    groups = {
        t: sum(1 << (k + 7) for k, s in enumerate(allowed) if s >> j & 1)
        for j, t in enumerate(special)
    }
    tight = set()
    for m in range(128):
        if m.bit_count() <= 3:
            x = m | groups.get(m, 0)
            tight.update((x, full ^ x))
    neighbors = [full ^ (1 << v) for v in range(n)]
    for x, y in row["steps"]:
        assert x in tight and y in tight
        assert h[x & 127] + h[y & 127] == h[(x & y) & 127] + h[(x | y) & 127]
        tight.update((x & y, x | y, full ^ (x & y), full ^ (x | y)))
        for v in ids(x & ~y):
            neighbors[v] &= ~(y & ~x)
        for v in ids(y & ~x):
            neighbors[v] &= ~(x & ~y)
    alive = full ^ 127
    for x in tight:
        for t, group in groups.items():
            if (x & t) == t:
                alive &= ~(group & ~x)
    return alive, groups, neighbors


def covers(alive, groups, neighbors, limit):
    required = set(neighbors[t] & alive for t in range(7))
    for triple, members in groups.items():
        for t in ids(triple):
            required.add(neighbors[t] & alive & members)
    # A subset requirement implies every superset requirement.
    clauses = [m for m in required if not any(k != m and k & m == k for k in required)]

    def visit(chosen, available, budget):
        missing = [v & available for v in clauses if not chosen & v]
        if not missing:
            for k in range(budget + 1):
                for more in combinations(ids(available), k):
                    yield chosen | sum(1 << v for v in more)
        elif budget:
            # Assign the first chosen member of an unmet clause, excluding earlier ones.
            for v in ids(min(missing, key=int.bit_count)):
                bit = 1 << v
                available ^= bit
                yield from visit(chosen | bit, available, budget - 1)

    yield from visit(0, alive, limit)


def viable(pick, groups, neighbors):
    if any((neighbors[v] & (pick | 127)).bit_count() < 3 for v in ids(pick)):
        return False
    for triple, members in groups.items():
        remaining = members & pick
        while remaining:
            stack = remaining & -remaining
            adjacent = 0
            while stack:
                remaining &= ~stack
                for v in ids(stack):
                    adjacent |= neighbors[v]
                stack = adjacent & remaining
            if adjacent & triple != triple:
                return False
    return True


def reject(pick, groups, neighbors, h, proof):
    vertices = [*range(7), *ids(pick)]
    tight = set()
    for i in range(128):
        if i.bit_count() <= 3:
            side = groups.get(i, 0)
            tight.add(i | sum(1 << j for j, v in enumerate(vertices) if side >> v & 1))
    for m, a in proof:
        assert type(m) is int and 0 <= m < 1 << len(vertices)
        assert type(a) is int and (a > 0 or m in tight)
    assert sum(a * h[m & 127] for m, a in proof) > 0
    for j, i in combinations(range(len(vertices)), 2):
        if neighbors[vertices[i]] >> vertices[j] & 1:
            assert sum(a for m, a in proof if ((m >> i) ^ (m >> j)) & 1) <= 0


def check(row):
    assert len(row["vector"]) == 63
    h = [0] + row["vector"]
    h += h[::-1]
    assert all(type(v) is int and v >= 0 for v in h)
    assert all(h[1 << t] > 0 for t in range(7))
    k = upper(row, h)
    alive, groups, neighbors = host(row, h)
    certificates = {tuple(v): proof for v, proof in row["exclusions"]}
    count = 0
    for chosen in covers(alive, groups, neighbors, k - 1):
        count += 1
        if viable(chosen, groups, neighbors):
            reject(chosen, groups, neighbors, h, certificates.pop(tuple(ids(chosen))))
    assert not certificates
    return (
        row["ray"],
        k,
        len(row["graph"]),
        len(groups),
        alive.bit_count(),
        count,
        len(row["exclusions"]),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    rows = json.loads(Path(__file__).with_name("proof.json").read_text())
    assert [x["ray"] for x in rows] == [110, 145, 146, 168, 180, 181]
    print(
        "ray, minimum internal vertices, edges, exceptional triples, labels, covers, exclusions"
    )
    for row in rows:
        print(*check(row), flush=True)
