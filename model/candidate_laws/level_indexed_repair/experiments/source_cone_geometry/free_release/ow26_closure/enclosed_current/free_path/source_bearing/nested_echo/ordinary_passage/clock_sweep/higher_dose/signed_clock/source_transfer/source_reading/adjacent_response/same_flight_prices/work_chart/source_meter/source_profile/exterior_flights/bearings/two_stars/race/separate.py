"""Receipt comparisons at 7 and 18 using separate intervals and one previous symbol."""

from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "curvature.py"))
SCALE = 10**24
OLD = (55_000_000, 3_996_000_000)
NEW = (80_000_000, 4_166_000_000)
# Relative origin at 18 for preparations A and B, respectively.
ORIGINS = (680158516, 4521420)
# Each word ends with the operation being priced. Columns are 7A, 18A, 7B, 18B.
# Word 45 never occurs at 18. No price is needed there.
PRICES = {
    "3": (667337428, 10000, 50000, 50000),
    "01": (10000, 11900681, 685475, 1268845),
    "03": (10000, 5751172, 50000, 5893600),
    "04": (707912, 3741923, 1389725, 1989960),
    "05": (4141194, 4309893, 4813075, 3239215),
    "12": (10000, 1807965, 4270210, 4245280),
    "13": (10000, 4774231, 50000, 3178625),
    "14": (577959, 10000, 1038985, 50000),
    "15": (3268265, 408662, 3667840, 69900),
    "20": (3687425, 9650070, 50000, 50000),
    "23": (4174389, 1092491, 423180, 3273365),
    "24": (4890102, 10000, 1043195, 155185),
    "25": (6858849, 191269, 3173270, 50000),
    "30": (10000, 3408132, 50000, 4723745),
    "31": (442078, 2560709, 1539180, 2272630),
    "32": (827062, 10000, 5110285, 2580240),
    "34": (10000, 10000, 50000, 50000),
    "35": (7316390, 357172, 50000, 50000),
    "40": (83022, 10000, 239485, 1818295),
    "41": (46085, 96928, 50000, 50000),
    "42": (652159, 423897, 4143985, 50000),
    "45": (7030121, None, 433020, None),
    "50": (1187226, 582964, 1624295, 3026030),
    "51": (165072, 10000, 768240, 50000),
    "52": (1147765, 684511, 5171040, 1026360),
}


def replacement(long):
    columns = (2, 3) if long else (0, 1)
    prices = {
        f"{h}.{word}": row[col]
        for h, col in zip((7, 18), columns, strict=True)
        for word, row in PRICES.items()
        if row[col] is not None
    }
    return ORIGINS[int(long)], prices


def power(n, h, upper):
    """Integer bound for SCALE * exp(n/h), with outward rounding."""
    # 1 + 1/h < exp(1/h) < 1 + 1/(h-1). Inversion swaps the bounds.
    d = h - int(upper == (n >= 0))
    a, b = (d + 1, d) if n >= 0 else (d, d + 1)
    factor = (SCALE * a + (b - 1) * upper) // b
    out = SCALE
    extra = (SCALE - 1) * upper
    k = abs(n)
    while k:
        if k & 1:
            out = (out * factor + extra) // SCALE
        factor = (factor * factor + extra) // SCALE
        k //= 2
    return out


def bound(values, constants, key, upper=False):
    """Bound SCALE * s * (Y/X - 1) for one required order."""
    h, endpoint = constants
    s, i, j = key
    x, y = values[7][i], values[18][j]
    up = upper if s > 0 else not upper
    return s * (power(y - x, h, up) + power(y - endpoint, h, up) - SCALE)


def priced(books, table):
    # Require an explicit price for every observed word, including the opening.
    assert all(
        C["word"](h, books[h], i, 2) in table[1]
        for h in (7, 18)
        for i in range(len(books[h]))
    )
    return C["ticks"](books, table, 2)


def earlier_fit(books, pairs, long, table):
    C["check_separate"](books, pairs, long)
    old = priced(books, table)
    before = [k for k, n in pairs.items() if n <= 296]
    assert len(before) == 1755
    assert min(bound(old, OLD, k) for k in before) * 20000 > SCALE
    misses = []
    for k, n in pairs.items():
        if n > 296 and bound(old, OLD, k) <= 0:
            assert bound(old, OLD, k, upper=True) < 0
            misses.append((n, k))
    target = (1, 850, 920) if long else (-1, 852, 922)
    assert len(misses) == (4 if long else 9)
    assert min(n for n, _ in misses) == 298 and (298, target) in misses
    return len(misses)


def comparisons(books, counts, pairs, long, one, two):
    # Entries 45..51 include the context for receipt 24.
    assert [sum(counts[18][i]) for i in (24, 25, 26)] == [46, 49, 51]
    assert list(books[18][44:51]) == [3, 5, 0, 1, 3, 2, 4]

    def intervals(values):
        u, v, w = values[18][24:27]
        return v - u, w - v

    assert intervals(one) == ((7473500, 2735425) if long else (17257876, 20000))
    assert intervals(two) == (295, 465)
    # The latest reachable receipt on the other book is recorded by sources().
    # Neither endpoint of the proposed comparison can reach the other.
    assert pairs[-1, 280, 262] == pairs[1, 278, 264] == 82
    assert max(j for s, i, j in pairs if s < 0 and i <= 280) == 262
    assert max(i for s, i, j in pairs if s > 0 and j <= 264) == 278
    assert bound(one, NEW, (-1, 280, 264)) * 1000 > 7 * SCALE
    assert two[18][264] - two[7][280] == (42 if long else 39)


def read_table(name, digest):
    raw = (HERE / name).read_bytes()
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def main():
    early = read_table(
        "separate.json",
        "65f6a57cc62a020d2942ed0c9e0c54ab0cc8b3caadd5255056ec75d6dba01c8f",
    )
    common = read_table(
        "replacement.json",
        "b03c3055ab691a5a748ad79c5c1ab5982ab823f314d8835ce0e6d458dc6e496b",
    )
    total = 0
    for label, long, books, counts, pairs in C["sources"]():
        C["check_windows"](long, pairs, counts)
        lost = earlier_fit(books, pairs, long, early["B" if long else "A"])
        one = priced(books, replacement(long))
        assert len(pairs) == 1789 and max(pairs.values()) == 302
        assert min(bound(one, NEW, k) for k in pairs) * 10000 > SCALE
        raw = sum(s * (one[18][j] - one[7][i]) <= 0 for s, i, j in pairs)
        assert raw == (6 if long else 13)
        two = C["ticks"](books, common, 3)
        C["check_costs"](pairs, two, 302, 10)
        comparisons(books, counts, pairs, long, one, two)
        print(
            label,
            "earlier misses",
            lost,
            "replacement passes",
            len(pairs),
            "without conversions misses",
            raw,
        )
        total += len(pairs)
    assert total == 5367
    print("Both replacements preserve all 5367 orders. The two comparison checks pass.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
