"""Half-rate calibration and orbit test. All counts use denominator 256."""

from collections import Counter
from itertools import product


TABLES = tuple(product((-1, 1), repeat=8))
SETTINGS = tuple(product(range(4), repeat=2))  # coordinate 2*i+b
RECORDS = tuple(product((-1, 0, 1), repeat=2))
WIN = (1, 1)


def answer(table, t):
    return table[t[0]], table[4 + t[1]]


def score(e, t, a):
    if e != WIN:
        return 0
    if t == (2, 2):
        return int(a[0] == a[1])
    for h in (0, 1):
        if t[h] < 2 and t[1 - h] == 2:
            return -int(a[h] != 1)
    return 0


def law(g, changed, physical_units=False):
    # Both intended indices are 0 with word (+,+).
    # The product case uses transformed words and decodes returned signs.
    # The synthetic control also uses the entire external setting g.
    # Returns joint counts with Alice's local answers in the intended units.
    read = Counter()
    for raw in TABLES:
        z, physical = [], list(raw)
        for h in range(2):
            k = 4 * h
            xi = g[k] * g[k + 1]
            reply = raw[k] if raw[k] * raw[k + 1] == xi else 0
            z.append(g[k] * reply)
        if changed and all(z):
            # Only the joint law at the unqueried index changes.
            # Apply the same relation to both b values in the intended units.
            for b in range(2):
                i, j = 2 + b, 6 + b
                physical[j] = g[j] * g[i] * raw[i] * z[0] * z[1]
        for t in SETTINGS:
            a = (physical[t[0]] * g[t[0]], physical[4 + t[1]] * g[4 + t[1]])
            if physical_units:
                read[(z[0] * g[0], z[1] * g[4]), t, answer(physical, t)] += 1
            else:
                read[tuple(z), t, a] += 1
    return read


def marginal(read, projection):
    totals = Counter()
    for (e, t, a), count in read.items():
        totals[projection(e, t, a)] += count
    return totals


def payoff(read):
    return sum(score(e, t, a) * count for (e, t, a), count in read.items())


def main():
    for table in TABLES:
        for h, i in product(range(2), repeat=2):
            first = 4 * h + 2 * i
            success = [xi for xi in (-1, 1) if table[first] * table[first + 1] == xi]
            assert len(success) == 1
            xi = success[0]
            assert all(
                answer(table, t)[h] == table[first] * xi ** (t[h] % 2)
                for t in SETTINGS
                if t[h] // 2 == i
            )
    base = law((1,) * 8, False)
    changed = law((1,) * 8, True)
    # Same submitted words and indices, same physical successful replies.
    # Only the synthetic control distinguishes the two settings here.
    g, other = (1,) * 8, (-1, -1) + (1,) * 6
    assert all(g[i] * g[i + 1] == other[i] * other[i + 1] for i in range(0, 8, 2))
    assert law(g, False, True) == law(other, False, True)
    for h, expected in ((g, 16), (other, -16)):
        counts = law(h, True, True)
        assert (
            sum(
                a * b * counts[WIN, (2, 2), (a, b)]
                for a, b in product((-1, 1), repeat=2)
            )
            == expected
        )
    for g in TABLES:
        assert law(g, False) == base
        assert law(g, True) == changed
    for h in range(2):

        def one(e, t, a):
            return e, t, a[h]

        assert marginal(base, one) == marginal(changed, one)
    unconditional = marginal(changed, lambda e, t, a: (t, a))
    assert unconditional == marginal(base, lambda e, t, a: (t, a))
    assert len(unconditional) == 64 and set(unconditional.values()) == {64}
    # Given a deterministic coherent Alice table, Bob chooses one
    # record for the whole setting vector menu, irrespective of t.
    bound = sum(
        max(sum(score(e, t, answer(table, t)) for t in SETTINGS) for e in RECORDS)
        for table in TABLES
    )
    assert (bound, payoff(base), payoff(changed)) == (8, 8, 16)
    print("All 256 flips agree. Conditional singles and unconditional pairs agree.")
    print(
        "Raw scores / 256    bound",
        bound,
        "product",
        payoff(base),
        "control",
        payoff(changed),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
