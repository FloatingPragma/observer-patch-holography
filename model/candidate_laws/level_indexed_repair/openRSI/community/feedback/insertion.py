"""Check complete Bell records for the insertion argument on three and four copies."""

from collections import defaultdict
from itertools import product
from math import prod


def labels(record, conflicting=False, altered=False):
    """Zero denotes failure, +/-1 the sign on success. Coordinates start at zero."""
    n = len(record)
    active = tuple(h for h, z in enumerate(record) if z)
    result = [(0, 1)] * n
    if len(active) == 1 and altered:
        result[active[0]] = (1, 1)
    target = None
    if len(active) == 2:
        i, j = active
        # 0 -> 1 -> ... -> n-1 -> 0, remaining edges go from low to high.
        target = i if (i, j) == (0, n - 1) else j
    if len(active) == 4:
        target = 3
    if target is not None and prod(record[h] for h in active if h != target) < 0:
        # Bob asks all flags in numerical order. Words after the first can
        # use its flag, before he has seen any successful sign.
        xi = -1 if conflicting and target > 0 and record[0] else 1
        result[target] = (1, xi)
    return result


def query(bits, h, label):
    j, xi = label
    u = 1 - 2 * ((bits >> (4 * h + 2 * j)) & 1)
    v = 1 - 2 * ((bits >> (4 * h + 2 * j + 1)) & 1)
    return u if u * v == xi else 0


def simulate(bits, n, conflicting, altered):
    z = [query(bits, h, (0, 1)) for h in range(n)]
    for h in reversed(range(n)):
        # Smaller indices still have their baseline proposals.
        # Prescribe success, using +1 temporarily to evaluate its label.
        z[h] = 1
        z[h] = query(bits, h, labels(z, conflicting, altered)[h])
    return tuple(z)


def influence(n, conflicting):
    edges = set()
    demands = set()
    for z in product((-1, 0, 1), repeat=n):
        read = labels(z, conflicting)
        for h, answer in enumerate(z):
            if answer:
                demands.add((h, *read[h]))
            if answer == 1:
                other = labels(z[:h] + (-1,) + z[h + 1 :], conflicting)
                edges.update((h, i) for i in range(n) if z[i] and read[i] != other[i])
    assert {(h, (h + 1) % n) for h in range(n)} <= edges
    assert any((h, j, -xi) in demands for h, j, xi in demands) == conflicting
    return sorted(edges)


def check(n, conflicting=False):
    print(
        "n =",
        n,
        "conflicting =",
        conflicting,
        "sign influence",
        influence(n, conflicting),
    )
    observed = defaultdict(list)
    for bits in range(1 << (4 * n)):
        z = simulate(bits, n, conflicting, False)
        observed[z].append(bits)
    assert len(observed) == 3**n
    checks = 0
    for z, tables in observed.items():
        read = labels(z, conflicting)
        mass = 1 << (3 * n - sum(map(bool, z)))
        for settings in product(range(-1, 4), repeat=n):
            mask, expected = 0, mass
            for h, setting in enumerate(settings):
                if setting != -1:
                    i, b = divmod(setting, 2)
                    mask |= 1 << (4 * h + setting)
                    j, xi = read[h]
                    expected *= z[h] * xi**b if i == j else 0
            exact = sum(1 - 2 * ((bits & mask).bit_count() & 1) for bits in tables)
            assert exact == expected, (z, settings, exact, expected)
            checks += 1
    print("Verified", checks, "moments from", 1 << (4 * n), "tables.")


def control():
    # Change only singleton questions to index 1. Inserting h now changes
    # its predecessor's own label when that predecessor changes its sign.
    for h in range(3):
        i = (h - 1) % 3
        reduced = []
        for value in (-1, 1):
            z = [0] * 3
            z[i], z[h] = value, 1
            # U_h,0 = U_h,1 = 1, R_h,0 = 1, R_h,1 = -1
            z[h] = query(1 << (4 * h + 3), h, labels(z, altered=True)[h])
            reduced.append(labels(z, altered=True)[i])
        assert reduced == [(1, 1), (0, 1)]
    observed = defaultdict(list)
    for bits in range(4096):
        observed[simulate(bits, 3, False, True)].append(bits)
    assert len(observed) == 27
    for z, tables in observed.items():
        assert len(tables) == 1 << (9 - sum(map(bool, z)))
    # Bob alone sees the right probabilities. Alice's sign disagrees.
    tables = observed[-1, 0, -1]
    assert len(tables) == 128
    wrong = sum(((bits >> 8) & 1) == 0 for bits in tables)
    assert wrong == 32
    print("Altered singleton control, wrong signs", wrong, "of", len(tables))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check(3)
    check(4, True)
    control()
