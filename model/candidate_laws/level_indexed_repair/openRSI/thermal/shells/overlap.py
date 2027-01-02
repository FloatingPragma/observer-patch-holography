"""Test the literal shared halves of successive two-purchase windows."""

from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
W = run_path(str(HERE / "windows.py"))
PAST = run_path(str(HERE.parent / "past_93.py"))

# Per letter: first inner interval, depth in pairs, last inner interval.
# Per command: strict floors in hundredths for the two different tests.
CASES = {
    (False, 0): ((3, 97, 9, 41, 43), (3, 52, 9, 27, 28), 479, 1749),
    (False, 1): ((4, 97, 8, 47, 49), (4, 52, 7, 27, 34), 394, 1074),
    (True, 0): ((3, 85, 11, 33, 34), (5, 64, 7, 41, 46), 179, 376),
    (True, 1): ((4, 85, 7, 37, 46), (6, 64, 7, 41, 43), 152, 296),
}


def enclosures(words, rev):
    # Recover marks only from signed local order and ordinal issue matches.
    f = PAST["fronts"](words, rev)
    lo, hi, at = 1, len(f[1]) - 1, 1
    inner = []
    while True:
        a = next((i for i, m in enumerate(f[1 - at]) if m >= lo), None)
        b = f[at][hi]
        if a is None or a >= b:
            break
        lo, hi, at = a, b, 1 - at
        if at == 1:
            inner.append((a, b))
    return (len(f[0]) - 1, len(f[1]) - 1), (*inner[0], len(inner), *inner[-1])


def limits(q, counts, case):
    left, right, gaps, deep = case
    m, n = left[2], right[2]
    assert Q(deep, 100) ** (m + n) < q ** (m * n)
    # If the two outer/inner mean-gap ratios were both at most L, the
    # product of the two elapsed ratios would be at most this number.
    upper = Q(1)
    for (_, last), (a, b, *_) in zip(counts, (left, right), strict=True):
        inside = b - a
        outside = last - 1 - inside
        assert min(inside, outside) > 0
        upper *= 1 + Q(gaps, 100) * Q(outside, inside)
    assert upper < q


def check():
    for fixed, name, digest, periods in [
        (False, "windows", W["SHA"], 41),
        (True, "fixed", W["FIXED"], 201),
    ]:
        data = W["H"]["R"]["read"](HERE / f"{name}.json.gz", digest)
        assert [k for k, *_ in data] == [
            [r, 0, 0, c, 113, 118] for r, c in product((False, True), (0, 1))
        ]
        for key, pool, routes in data:
            rev, cmd = key[0], key[3]
            route = routes[0]
            assert len(pool) == 2 and route == [0, 0, 1, 1] * periods
            case = CASES[fixed, cmd]
            purchases = (
                ({3: 156, 10: 364}, {3: 316, 21: 48, 10: 156})
                if fixed
                else ({3: 52, 10: 468}, {3: 468, 10: 52})
            )
            counts = []
            for letter, (words, _) in enumerate(pool):
                # Each book returns to its opening balance at clearance.
                for u, word in zip(W["D"], words, strict=True):
                    net = sum(1 if k < 3 else -1 for k in bytes.fromhex(word))
                    assert net == purchases[letter].get(u, 0)
                ends, intervals = enclosures(words, rev)
                assert intervals == case[letter]
                counts.append(ends)
            low, high = (66, 90) if fixed else (54, 102)
            assert counts == [(low, high), (high, low)]
            limits(Q(high, low), counts, case)
            covered = []
            for i in range(0, len(route) - 3, 2):
                a, b, c, d = route[i : i + 4]
                assert a == b and b != c and c == d
                covered.extend([i + 1, i + 2])
            assert covered == list(range(1, len(route) - 1))
            print(name, rev, cmd, len(covered) // 2, "disjoint pairs of shared halves")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
