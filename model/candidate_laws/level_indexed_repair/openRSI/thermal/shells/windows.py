"""Replay overlapping exposures and the finite obstruction to additive durations."""

from fractions import Fraction as Q
from itertools import product
from math import isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
H = run_path(str(HERE / "headline.py"))
D = H["D"]
READ = run_path(str(HERE / "cuts.py"))["observe"]
SHA = "e3f3bad8d0a956267d646a19c8cd9e4d245304383267391c6f2feb31166783ee"
FIXED = "05edf213e8937de6b6e45ed22259bd5c19835954b0e24161a628f2ccbbdfeaee"


def endpoints(series, n, low, middle, high):
    # A contiguous half is counted once on each side of the shifted difference,
    # apart from the first and last terms. Work in normalized low-first order.
    assert len(series) >= 4 * n + 1
    assert series[: 4 * n + 1] == [low, middle, high, middle] * n + [low]


def decode(tables, paths, expected):
    for site, table in tables.items():
        width = next(
            w
            for w in range(1, 100)
            if all(
                a[:w] != b[:w]
                for a, x in table.items()
                for b, y in table.items()
                if x != y
            )
        )
        assert width == expected[site]
        # The letter determines the number of subsequent entries to consume.
        lens = {x: len(m) for m, x in table.items()}
        assert all(lens[x] == len(m) >= width for m, x in table.items())
        prefix = {m[:width]: x for m, x in table.items()}
        for reports, route in paths:
            stream = b"".join(reports[j][site] for j in route)
            k = 0
            decoded = []
            while k < len(stream):
                x = prefix[stream[k : k + width]]
                assert table[stream[k : k + lens[x]]] == x
                decoded.append(x)
                k += lens[x]
            assert decoded == route and k == len(stream)
        print("observer and decisive prefix", site, width)


def panel(fixed):
    file, digest = ("fixed.json.gz", FIXED) if fixed else ("windows.json.gz", SHA)
    data = H["R"]["read"](HERE / file, digest)
    assert [key for key, *_ in data] == [
        [pr, 0, 0, c, 113, 118] for pr, c in product((False, True), (0, 1))
    ]
    params = [(156, 0), (364, 48)] if fixed else [(52, 0), (468, 0)]
    letters = [[0, 0, 1, 1] * 201] if fixed else [[0, 0, 1, 1] * 41, [0, 1, 0, 1] * 41]
    tables = {8: {}, 23: {}}
    paths = []
    for key, pool, routes in data:
        rev, cmd = key[0], key[3]
        assert len(pool) == 2 and letters == routes
        reports = []
        for j, (x, h) in enumerate(params):
            words, hands = pool[j]
            assert hands == list(H["S"]["START"][cmd])
            assert (hands, words) == H["regenerate"](
                not cmd, rev, cmd, [x, 520 - x, h, 0, -1]
            )
            counts = H["R"]["counts"](words)
            assert counts[0] + counts[-1] == 156
            assert counts[0] == (66 + 24 * j if fixed else 54 + 48 * j)
            if fixed:
                assert counts[list(D).index(38)] == 126
            report = READ(words, rev)
            for site, m in report.items():
                assert tables[site].setdefault(m, j) == j
            reports.append(report)
        counts = [H["R"]["counts"](w) for w, _ in pool]
        for route in routes:
            paths.append((reports, route))
            for site, skip in [(19, 0), (40, 2)]:
                n = [counts[i][list(D).index(site)] for i in route]
                sums = [a + b for a, b in zip(n, n[1:])]
                if fixed:
                    endpoints(sums[skip:], 200, 132, 156, 180)
                elif route == routes[0]:
                    endpoints(sums[skip:], 40, 108, 156, 204)
                else:
                    assert set(sums) == {156}
        if not fixed:
            for site in (0, -1):
                assert len({"".join(pool[j][0][site] for j in r) for r in routes}) == 1
    decode(tables, paths, {8: 2, 23: 5} if fixed else {8: 48, 23: 48})
    cases = sum(len(r) for _, r in paths)
    print(file, cases, "halves", cases - len(paths), "pairs")
    return cases


def lower_root(x):
    scale = 10**10
    return Q(isqrt(x * scale**2), scale)


def finite_margin():
    error = Q(9, 10000)
    a = lower_root(108) + Q(1, 10**10)
    b = lower_root(204) + Q(1, 10**10)
    m = lower_root(156)
    assert 80 * m * (1 - error) > (41 * a + 40 * b) * (1 + error)
    # With each normalized high price at least t, the two unit vectors
    # would have a midpoint too short to reach the ellipse.
    t = Q(1147, 1000)
    assert t * t < Q(15, 11)
    assert (1 + t + Q(1, 200)) ** 2 < 2 * (1 + t * t)

    # Asymmetric control for the finite rank and overlap tests. The factor
    # that normalizes the midpoint lies in this rational enclosure.
    v = Q(1001, 1000)
    u = Q(15, 11) / v
    w = (v * v - 1) / ((u * v) ** 2 - 1)
    z = (u * u - 1) / ((u * v) ** 2 - 1)
    assert w + z * v * v == w * u * u + z == 1
    length2 = w * ((1 + u) / 2) ** 2 + z * ((1 + v) / 2) ** 2
    upper = Q(10001, 10000)
    assert length2 < 1 < upper**2 * length2
    for multiplier in (1, upper):
        for a, b in [(Q(1), u), (v, Q(1))]:
            middle = (a + b) * multiplier / 2
            assert min(a, b) < middle < max(a, b)
            half = Q(1, 2)
            for target in ([a, middle, b, middle] * 201)[:-1]:
                half = target - half
                assert half > 0
    print("relative error excluded", error, "common contrast bound", t * t)


def check():
    assert panel(False) == 1312
    assert panel(True) == 3216
    finite_margin()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
