"""Test two repeated paths against 19 and 40 without assigning optical lengths."""

from collections import Counter
from fractions import Fraction as Q
from itertools import groupby
from pathlib import Path
from runpy import run_path

STATIC = run_path(str(Path(__file__).resolve().with_name("static.py")))
BASE = STATIC["BASE"]
T, C, U = (BASE[k] for k in ("T", "C", "U"))
positions = BASE["occurrences"]


def arms_at_23(row, book):
    # 23 can carry a backlog. A run of issues has at most three payments.
    # The final 40 intake is recorded before another response is due.
    z = tuple(tuple(map(abs, g)) for _, g in groupby(book, key=lambda v: v > 0))
    incoming, outgoing = z[::2], z[1::2]
    assert len(incoming) == 200 and len(outgoing) == 199
    assert all(40 in g and len(set(g)) == len(g) <= 3 for g in incoming)
    assert all(len(set(g)) == len(g) <= 3 for g in outgoing)
    paid = {i: n for u, i, n in row[6] if u == 23}
    assert len(paid) == sum(u == 23 for u, _, _ in row[6])
    available = pos = 0
    for i, (g, issues) in enumerate(zip(incoming[:-1], outgoing, strict=True), 1):
        pos += len(g)
        available += len(g) + paid.pop(pos, 0)
        assert len(issues) == min(available, 3)
        available -= len(issues)
        pos += len(issues)
        if i >= 175:
            assert available == 0
    assert not paid
    return incoming, outgoing


def inspect(row, extra):
    b = BASE["decode"](row)
    obs = {u: BASE["groups"](b[u], row[6], u) for u in (8, 21, 38)}
    obs[23] = arms_at_23(row, b[23])
    assert all(19 in g for g in obs[8][0]) and len(obs[8][0]) == 200

    # A receipt can have further payers. Follow each payment by its rank on
    # this directed contact, not by a matching date in a chart.
    def source(v, u):
        return dict(zip(positions(obs[v][0], u), positions(obs[u][1], v), strict=True))

    left = source(8, 21)
    right = source(23, 38)
    a = source(21, 8)
    c = source(21, 38)
    e = source(38, 21)
    f = source(38, 23)
    for i in (196, 200) if extra else (194, 198):
        k = i - 2
        j = left[i]
        z = right[k]
        assert i >= 82 + 4 * row[1] + 40
        assert (a[j - 2], a[j - 1], a[j]) == (i - 5, i - 3, i - 1)
        assert j == left[i - 4] + 2
        assert e[z] == j - 1 and c[j] == z + 1
        assert (f[z - 1], f[z + 1]) == (k - 3, k)
        assert obs[38][0][z - 1 : z + 1] == [(21,), (23,)]
    return obs


def records():
    totals = Counter()
    for rows, extra in (
        (T["records"](), False),
        (C["records"](), False),
        (U["records"](T), False),
        (STATIC["MENU"]["PANEL"]["records"](), True),
    ):
        lookup = {tuple(r[:6]): r for r in rows}
        assert len(lookup) == len(rows)
        for key, row in lookup.items():
            if key[0]:
                continue
            a = inspect(row, extra)
            b = inspect(lookup[True, *key[1:]], extra)
            for u, (rx, tx) in a.items():
                assert b[u][1] == tx
                assert list(b[u][0]) == [g[::-1] for g in rx]
            totals[extra] += 1
    assert totals == {False: 352, True: 144}
    print("Two linked returns per priority pair", dict(totals))


def algebra():
    # With R=2^S and additive flight unit one, slopes and offsets
    # are rational for these integer wait times. Check two points.
    n = 0
    for length in range(1, 6):
        for spare in range(4):
            for x in range(2 * length + 1):
                for lag in range(3):
                    direct = 2 * length * 2**lag
                    via = (x * 2 ** (1 + spare) + 2 * length - x) * 2 ** (lag + spare)
                    assert (via == direct) == (spare == 0 and x == 0)
                    for z in (Q(16), Q(64)):
                        a = z / Q(2) ** (2 * length)
                        assert a + via >= a + direct
                    n += 1
    print(n, "first intercept comparisons")


def ceiling():
    """Independent flight-time ceiling checks, including the q=0 boundary."""
    half = 4
    period = 2 * half
    ratio = 2 ** (4 * period)
    k = 2 * period * 2**period
    # b=ln 2 > 1/2. Enlarge C so the checked estimate is rational.
    c = 2 ** (half + 2 * period + 1)
    count = 0
    for x in (2**24, 2**27):

        def cost(y):
            return 2 * ratio * y + (ratio + 1) * (k + c) + Q(2 * c * k, y)

        envelope = max(cost(x // 2), cost(2 * x))
        assert cost(x) < envelope
        for p in range(1, 4):
            for q in range(4):
                t = 2 * (p + q)
                w = 2 * (p + q * 2 ** (half - q)) * 2 ** (3 - p)
                gap = w - Q(t * 2 ** (3 - p), 2**q)
                linear = 2 * q * (1 - Q(1, 2**half))
                assert w <= k and gap >= linear
                for d in range(1, 4):
                    for step in range(2 * d + 1):
                        need = Q(0)
                        for y in (x, x * ratio):
                            via = Q(y, 2**t) + w
                            direct = Q(y, 2**step) + step * 2 ** (3 - d)
                            need = max(need, via / direct - 1, direct / via - 1)
                        assert need * envelope >= linear * (ratio - 1)
                        if q == 0 and d == p and step == 2 * p:
                            assert need == linear == 0
                        count += 1
    assert count == 360
    print(count, "controls for the optical time ceiling")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    algebra()
    ceiling()
    records()
