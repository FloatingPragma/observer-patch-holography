"""Two extreme purchases. Price every carried receipt across all three laps."""

from fractions import Fraction as Q
from functools import cache
from itertools import product
from pathlib import Path
from runpy import run_path

R = run_path(str(Path(__file__).resolve().with_name("fronts.py")))
BIT = (0, 1)
SIZES = (96, 216)
PERIOD = (2, 3)


def data():
    """Index by command and purchase setting. Order the two books short, long."""
    rows = {}
    panel_data = R["read"]()
    assert {(key[0], key[3]) for key, *_ in panel_data} == set(product(BIT, repeat=2))
    for key, *panel in panel_data:
        rev, cmd = key[0], key[3]
        for x in BIT:
            grants, start, *laps = panel[10 * x]
            assert grants == [3, 1040 * x, 10, 1040 * (1 - x)]
            assert start == [121, 122] and len(laps) == 3
            records = []
            for role, n in enumerate(SIZES):
                u = role ^ x  # 19 first in the native file
                q = []
                for words, raw in laps:
                    assert len(raw[u]) == n
                    assert R["endpoint"](words, u) == bytes(
                        (3, 1 + u, 3, 2 * (1 - u), 3, u)
                    ) * (n // 3)
                    q.extend(k - start[1 - u] for k in raw[u])
                assert q[0] == -1 and (q[1] > 0) == (role == 0)
                assert (q[1] == 2 if role == 0 else q[2] > 0) == bool(x)
                records.append(tuple(q))
            assert rows.setdefault((cmd, x), records) == records
            assert rev in BIT
    assert len(rows) == 4
    return rows


def merged(rows, settings, commands=BIT):
    return [
        list(
            map(
                max,
                zip(
                    *(rows[c, x][u] for c, x in product(commands, settings)),
                    strict=True,
                ),
            )
        )
        for u in BIT
    ]


def heights(f, expected):
    """First-lap longest alternating chain. Test its extension on *raw* marks."""

    @cache
    def height(u, i):
        j = f[u][i - 1]
        return 1 + height(1 - u, j) if j > 0 else 0

    h = [[height(u, i) for i in range(1, n + 1)] for u, n in enumerate(SIZES)]
    assert tuple(r[-1] for r in h) == expected
    size = max(expected)

    def periodic(u, i):
        lap, k = divmod(i - 1, SIZES[u])
        return size * lap + h[u][k]

    for u in BIT:
        assert h[u] == sorted(h[u]) and h[u][0] == 0
        for i, j in enumerate(f[u], 1):
            if j > 0:
                assert periodic(u, i) >= periodic(1 - u, j) + 1
    return h


def flags(rows, commands, side):
    """Pareto frontier of the two link counts. Local order advances for free."""
    g = [merged(rows, [x], commands) for x in BIT]

    @cache
    def pairs(u, i):
        if not i:
            return {(0, 0)}
        points = pairs(u, i - 1).copy()
        for x in BIT:
            j = g[x][u][i - 1]
            if j > 0:
                points.update((a + 1 - x, b + x) for a, b in pairs(1 - u, j))
        best = set()
        largest = -1
        for a, b in sorted(points, reverse=True):
            if b > largest:
                best.add((a, b))
                largest = b
        return best

    return pairs(side, SIZES[side])


def timing(rows, role_only, tariff):
    """One lookup per role or one per role and prefix-identified setting."""
    size = 84 if role_only else 64
    h = (
        [heights(merged(rows, BIT), (84, 83))] * 2
        if role_only
        else [
            heights(merged(rows, [0]), (63, 64)),
            heights(merged(rows, [1]), (64, 63)),
        ]
    )
    assert h[0][1][:2] == h[1][1][:2] == [0, 0]
    eps = Q(1, 10 * size)
    flight = Q(1, size) - eps

    def reading(prefix):
        # No station, purchase, command, final mark or cut number as input.
        if len(prefix) == 1:
            return 6 * eps / 432
        u = int(prefix[1] <= 0)
        p = tariff[u]
        lap, k = divmod(len(prefix) - 1, SIZES[u])
        if role_only:
            height = h[0][u][k]
        elif u == 1 and len(prefix) == 2:
            height = 0
        else:
            setting = int(prefix[1] == 2 if u == 0 else prefix[2] > 0)
            height = h[setting][u][k]
        return p * (lap + (1 - eps) * height / size) + eps * (p * k + 6) / 432

    for (_, x), marks in rows.items():
        times = []
        for u, n in enumerate(SIZES):
            p = tariff[u]
            dates = [Q(0)]
            for i in range(1, 3 * n + 1):
                lap, k = divmod(i - 1, n)
                # Anonymous proper reading from the initial local mark sequence.
                date = lap + (1 - eps) * h[x][u][k] / size + eps * (k + Q(6, p)) / 432
                assert date + eps / 1728 < lap + 1
                assert dates[-1] + eps / 1728 < date
                prefix = marks[u][:i]
                assert reading(prefix) == p * date
                dates.append(date)
            times.append(dates)
        for u in BIT:
            for i, j in enumerate(marks[u], 1):
                if j > 0:
                    assert times[u][i] > times[1 - u][j] + flight + eps / 1728


def uniform(rows):
    # Alpha and beta in 1/864 of the local proper unit.
    assert rows[0, 0][0][1] == 4 and rows[1, 1][0][51] == 116
    assert Q(4 - 1, 216) - Q(2 - 1, 96) == Q(3, 864)
    assert Q(116 - 1, 216) - Q(52 - 1, 96) == Q(1, 864)
    for (c, x), marks in rows.items():
        first = (11, 5) if c == 0 else (10, 10)

        def date(u, i):
            return Q(first[u ^ x], 864 * PERIOD[u]) + Q(i - 1, SIZES[u])

        for u in BIT:
            assert 0 < date(u, 1) and date(u, SIZES[u]) < 1
            for i, j in enumerate(marks[u], 1):
                if j > 0:
                    assert date(u, i) > date(1 - u, j)


def direct(rows):
    """Opposite comparisons of the delay using long-to-short marks alone."""
    for c in BIT:
        left, right = (rows[c, x][0] for x in BIT)
        for advancing, last in ((False, (6, 4)[c]), (True, (7, 13)[c])):
            strict = []
            for i in range(1, SIZES[0]):
                if min(left[i], right[i]) <= 0:
                    continue
                if advancing and (left[i] == left[i - 1] or right[i] == right[i - 1]):
                    continue
                strict.append((i + 1, left[i], right[i]))
            first = next(
                (a, b)
                for a, b in product(strict, repeat=2)
                if a[0] < b[0] and (a[1] - a[2]) * (b[1] - b[2]) < 0
            )
            assert (first[0][0], first[1][0]) == (2, last)
            assert not any(
                (a[1] - a[2]) * (b[1] - b[2]) < 0
                for a, b in product(strict, repeat=2)
                if max(a[0], b[0]) < last
            )
            print("Command, both advancing, conflicting marks", c, advancing, first)


def check():
    rows = data()
    for role_only, tariff in product((False, True), (PERIOD, (1, 1))):
        timing(rows, role_only, tariff)
    assert (42, 42) in flags(rows, BIT, 0)
    assert 42 * R["log_lower"](Q(9, 4)) > Q(3405, 100)
    assert {(39, 40), (40, 39)} <= flags(rows, [0], 1)
    assert {(36, 37), (37, 36)} <= flags(rows, [1], 0)
    uniform(rows)
    direct(rows)
    print(
        "Flight suprema 1/64 and 1/84. Both rate contrasts pass. Uniform control checked."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
