"""Exact controls for the three-run equality criterion."""

from collections import Counter
from fractions import Fraction as Q


def cases(m, n, ell, d):
    extra = int(ell > m)
    gap = m + n + extra - d
    k, u = d - (n - 1 + extra), d - m
    assert gap >= 1 and k == m + 1 - gap and u == n + extra - gap
    r = max(1, max(k, u) // gap)
    plans = []
    # (row, column), deterministic zeros, clock size, target, clock bit,
    # exit bit, deterministic ones after exit, terminal zero state.
    if not extra:
        if u >= r * gap:
            plans.append(("A1", m, u, n, 1, 1, 0, False))
        if k >= r * gap and ell < k:
            plans.append(("A2", 0, k, m + 1, 0, 1, n - 1, False))
        if k - 1 >= r * (gap + 1):
            plans.append(("A3", 0, k - 1, m + 1, 0, 1, n - 1, True))
    else:
        if k >= r * gap:
            plans.append(("B1", 0, k, m + 1, 0, 1, n - 1, True))
        if u >= r * gap and ell == m + 1:
            plans.append(("B2", m, u, n + 1, 1, 0, 0, False))
        if u - 1 >= r * gap:
            plans.append(("B3", m, u - 1, n, 1, 1, 0, True))
    return r, plans


def device(r, zeros, size, target, bit, exit_bit, ones, terminal):
    h = target - size
    assert h > 0 and size // h == r
    den = r + 1
    d = zeros + size + ones + int(terminal)
    rows = []
    for s in range(d):
        nxt = (s + 1) % d
        if s < zeros:
            row = [(0, nxt, den)]
        elif s < zeros + size:
            end = s - zeros + 1
            emit = exit_bit if end == size else bit
            row = [(emit, nxt, den)]
            if end % h == 0:
                row = [(emit, nxt, r), (bit, s + 1 - h, 1)]
        elif s < zeros + size + ones:
            row = [(1, nxt, den)]
        else:
            row = [(0, s, den)]
        assert sum(x for _, _, x in row) == den
        assert all(0 <= j < d for _, j, _ in row)
        rows.append(row)
    return rows


def probability(word, rows, r):
    mass = [1] + [0] * (len(rows) - 1)
    for bit in word:
        after = [0] * len(rows)
        for i, x in enumerate(mass):
            if x:
                for emit, dest, weight in rows[i]:
                    if emit == bit:
                        after[dest] += weight * x
        mass = after
    return Q(sum(mass), (r + 1) ** len(word))


def check():
    # For ell>m+1 the classification no longer depends on ell.
    counts = Counter()
    labels = Counter()
    for m in range(1, 24):
        for n in range(1, 25 - m):
            for ell in range(1, m + 3):
                word = [0] * m + [1] * n + [0] * ell
                text = bytes(word)
                repeat = max(
                    i for i in range(len(word)) if text[len(word) - i :] in text[:-1]
                )
                N = len(word) - repeat
                assert N == m + n + (ell > m)
                for d in range(1, N):
                    r, plans = cases(m, n, ell, d)
                    assert r <= max(1, d // (N - d))
                    if N > 2 * d:
                        assert not plans
                    if N == d + 1:
                        exception = (ell == m and m > n - 1) or (ell >= m + 2 and n > m)
                        assert bool(plans) != exception
                        assert ((r == d) and bool(plans)) == (n == 1 and ell < m)
                        case = "single"
                    else:
                        case = "quarter" if r == 1 else "higher"
                    labels[case, bool(plans)] += 1
                    for name, *plan in plans:
                        rows = device(r, *plan)
                        assert len(rows) == d
                        assert probability(word, rows, r) == Q(r, r + 1) ** (r + 1)
                        counts[name] += 1
    assert set(counts) == {"A1", "A2", "A3", "B1", "B2", "B3"}
    for m, ell in ((7, 5), (6, 7)):
        for delta in (0, 1):
            r, plans = cases(m, 7, ell + delta, 12)
            assert r == 3 and bool(plans) == (delta == 0)
    assert labels == {
        ("higher", True): 8200,
        ("higher", False): 1454,
        ("quarter", True): 6015,
        ("quarter", False): 30929,
        ("single", True): 2576,
        ("single", False): 276,
    }
    assert sum(counts.values()) == 20087
    for case in ("single", "quarter", "higher"):
        print(
            case,
            "constructed equalities",
            labels[case, True],
            "strict cases by criterion",
            labels[case, False],
        )
    print("Device tests including overlaps", dict(sorted(counts.items())))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
