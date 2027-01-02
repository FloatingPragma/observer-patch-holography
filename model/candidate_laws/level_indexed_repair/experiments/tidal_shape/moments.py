"""Reproduce the regional entropy forecast and certify a six-moment test."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path

READ = run_path(str(Path(__file__).with_name("overlaps.py")))
N = 23
ERROR = Q(1, 10**11)


def log_bounds(x):
    # 2 atanh((x-1)/(x+1)) with the tail bounded by a geometric series.
    assert 1 <= x <= 2
    r = (x - 1) / (x + 1)
    lo = 2 * sum(r**i / i for i in range(1, 41, 2))
    return lo, lo + 2 * r**41 / (41 * (1 - r * r))


def logarithms():
    lo2, hi2 = log_bounds(Q(2))
    values = {}
    for n in range(1, N + 1):
        k = n.bit_length() - 1
        lo, hi = log_bounds(Q(n, 2**k))
        lo, hi = k + lo / hi2, k + hi / lo2
        q = Q(round(lo * 10**13), 10**13)
        assert q - ERROR / 2 < lo <= hi < q + ERROR / 2
        values[n] = q
    return values


def inverse(rows):
    n = len(rows)
    a = [row + [Q(i == j) for j in range(n)] for i, row in enumerate(rows)]
    for i in range(n):
        p = next(j for j in range(i, n) if a[j][i])
        a[i], a[p] = a[p], a[i]
        a[i] = [x / a[i][i] for x in a[i]]
        for j in range(n):
            if i != j:
                a[j] = [x - a[j][i] * y for x, y in zip(a[j], a[i], strict=True)]
    return [r[n:] for r in a]


def certify(a, corner, floor, band):
    n = len(a)
    b = inverse(a)
    norm = max(sum(map(abs, r)) for r in b)
    gain = max(
        sum(abs(sum(x * s for x, s in zip(r, v, strict=True))) for r in b)
        for v in product((-1, 1), repeat=n)
    )
    # Distance in max-entry norm to any singular table.
    lower = 1 / gain - ERROR
    assert lower > floor
    # A change of this one entry alone must kill the determinant.
    i, j = corner
    delta = n * ERROR * norm
    assert delta < 1
    rho = norm * delta / (1 - delta)
    assert abs(b[j][i]) > rho
    forecasts = [
        a[i][j] + s * ERROR - 1 / (b[j][i] + t * rho)
        for s, t in product((-1, 1), repeat=2)
    ]
    assert Q(band[0]) < min(forecasts) <= max(forecasts) < Q(band[1])
    print(
        "rank",
        n,
        "max-entry correction >",
        float(lower),
        "corner",
        float(a[i][j]),
        "rank-six prediction in",
        band,
    )


def census(groups, books):
    geo = READ["load"](READ["BASE"]["CUT"] / "books-202-1500.json.gz")
    sites = {int(h): v for h, v in geo["sites"].items()}
    starts = sorted(set(next(iter(books.values()))).difference(*groups.values()))
    assert starts == list(range(195, 240, 2)) and len(starts) == N
    logs = logarithms()
    responses = {}
    for c, group in groups.items():
        rim = [h for h in group if not set(sites[h]["priority"]) <= set(group)]
        assert len(rim) == 25
        if c == 3:
            assert 94 in group and 94 not in rim
        missed = set()
        classes = 0
        for j, rows in books.items():
            matches = {}
            counts = Counter()
            raw = set()
            for k in starts:
                book = rows[k]

                def receipts(h):
                    return book.get(h, b"")[::2].translate(READ["SLOT"])

                boundary = tuple(map(receipts, rim))
                bit = c == 3 and receipts(94)[:1] == b"\x02"
                report = (boundary, bit)
                full = tuple(book.get(h, b"") for h in group)
                assert all(
                    len(x) % 2 == 0
                    and 255 not in x[::2].translate(READ["SLOT"])
                    and all(x[1::2].translate(READ["ISSUE"]))
                    for x in full
                )
                assert matches.setdefault(report, full) == full
                raw.add(boundary)
                counts[report] += 1
            if len(raw) < len(matches):
                missed.add(j)
            classes += len(matches)
            responses[j, c] = logs[N] - sum(n * logs[n] for n in counts.values()) / N
        assert missed == (
            {(1513, k) for k in ("3/0", "3/3", "7/0", "7/3")} if c == 3 else set()
        )
        print("centre", c, "resolved classes", classes)
    return responses


def check():
    groups, books = READ["collect"]()
    reports = census(groups, books)
    for seed, indices, centres, corner, floor, band in (
        (
            1512,
            (0, 1, 2, 4, 5, 6, 7),
            (2, 6, 7, 8, 9, 18, 19),
            (0, 2),
            "0.00353",
            ("0.26077", "0.26078"),
        ),
        (
            1521,
            (0, 1, 3, 4, 5, 6, 7),
            (1, 3, 6, 7, 8, 18, 19),
            (3, 3),
            "0.0101",
            ("-0.03231", "-0.03230"),
        ),
    ):
        table = []
        for i in indices:
            m = 2 * (i // 2)
            d = 3 * (i % 2)
            table.append(
                [
                    reports[(seed, f"{m + 1}/{d}"), c] - reports[(seed, f"{m}/{d}"), c]
                    for c in centres
                ]
            )
        certify(table, corner, Q(floor), band)
    # All changes from the reference grant choice at one opening.
    keys = READ["KEYS"]
    a = [
        [reports[(1512, k), c] - reports[(1512, keys[0]), c] for c in groups]
        for k in keys[1:]
    ]
    b = inverse(
        [
            [sum(x * y for x, y in zip(u, v, strict=True)) for u in zip(*a)]
            for v in zip(*a)
        ]
    )
    # Gram error per entry <= 15*(2*5+ERROR)*ERROR, since each entropy is below 5 bits.
    assert max(sum(map(abs, r)) for r in b) * 10 * 15 * (10 + ERROR) * ERROR < 1
    print("1512, arbitrary funding contrasts: rank ten")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
