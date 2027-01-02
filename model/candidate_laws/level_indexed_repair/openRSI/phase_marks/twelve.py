"""Sharp clock costs for eleven and twelve distinct answers. See TWELVE.md."""

from fractions import Fraction as Q
from functools import lru_cache
from itertools import groupby
from pathlib import Path
from runpy import run_path

TEN = run_path(str(Path(__file__).with_name("ten.py")))
EXTRA = (
    (
        2,
        4,
        1420,
        2020,
        818,
        [6953, 1250, 3833, 6070, 3656, 2633, 1462],
        [19759, 6652, 394, 3000, 2237, 518, -314],
    ),
    (
        3,
        3,
        1280,
        1500,
        875,
        [-6503, 3477, 3511, 16300, 8040, 1216, 2087],
        [25884, 7482, -1549, 5619, 0, 0, 206],
    ),
    (
        3,
        3,
        1360,
        1710,
        832,
        [6022, 3643, 1127, 5121, 4106, 4865, 1786],
        [21663, 7504, 3982, -473, 159, -60, 533],
    ),
    (
        3,
        4,
        1270,
        1580,
        871,
        [-891, 988, 3437, 8483, 8926, 2414, 2874, 1549],
        [22022, 10264, 831, 3793, 1297, 265, 1082, 252],
    ),
    (
        3,
        6,
        1280,
        1860,
        860,
        [4476, 2154, 693, 3410, 4086, 4689, 3099, 2409, 1674, 798],
        [20317, 7801, 3477, 597, 1904, 1697, 1821, 704, 83, -112],
    ),
    (
        5,
        9,
        1210,
        1840,
        900,
        [
            3746,
            2489,
            1534,
            896,
            392,
            1615,
            2458,
            2892,
            2934,
            2958,
            2147,
            1791,
            1390,
            948,
            456,
        ],
        [20013, 9267, 5164, 2859, 1641, 281, 678, 935, 954, 632, 1160, 640, 282, 81, 2],
    ),
)
N = 32
SCALE = TEN["SCALE"]


@lru_cache(None)
def trig(n):
    # The earlier grid uses half these angles.
    x, y = TEN["trig"](n)
    return (x * x - y * y) // SCALE, (2 * x * y) // SCALE


def certificate(m, span, a, b, c, cc, ss):
    assert TEN["N"] == 2 * N and SCALE == 10**12
    assert 1 <= m and 1 <= span and 1000 < a < b
    assert len(cc) == len(ss) == m + span + 1
    weights = [abs(i) + abs(j) for i, j in zip(cc, ss, strict=True)]
    rates = [1000 * i for i in range(1, m + 1)] + [
        a + 1000 * i for i in range(span + 1)
    ]
    upper = [r + (b - a if k >= m else 0) for k, r in enumerate(rates)]
    assert max(upper) <= 11000
    assert 11 * 10000 - sum(weights) > Q(220 * c, 7)
    # Precompute the rotation shared by all shifted frequencies.
    rotations = [trig((b - a) * j) for j in range(11 * N + 1)]
    least = None
    for i in range(11 * N + 1):
        fixed = 10000 * i * SCALE
        u = v = 0
        for k, r in enumerate(rates):
            co, si = trig(r * i)
            x = co * cc[k] + si * ss[k]
            if k < m:
                fixed += N * x
            else:
                u += x
                v += co * ss[k] - si * cc[k]
        value = fixed * SCALE + N * min(u * p + v * q for p, q in rotations[: i + 1])
        if least is None or value < least:
            least = value
    low = Q(least, 10000 * N * SCALE**2)
    curvature = Q(sum(w * r * r for w, r in zip(weights, upper, strict=True)), 10**10)
    floor, bound = {
        (2, 4, 1420): (2584, 40),
        (3, 3, 1280): (2811, 29),
        (3, 3, 1360): (2666, 29),
        (3, 4, 1270): (2776, 38),
        (3, 6, 1280): (2746, 63),
        (5, 9, 1210): (2860, 114),
    }[m, span, a]
    assert low > Q(floor, 1000) and curvature < bound
    lower = Q(floor, 1000) - Q(bound, 8 * N**2) - Q(500, SCALE)
    assert lower > Q(c, 1000) * Q(22, 7)


UNIT = 10**7
SECTORS = TEN["SECTORS"] + EXTRA


def exclude(word, label, runs, adj, amount, start, end, limit):
    low = {label: start}
    for h, run in runs.items():
        if h == label:
            continue
        s = adj[label, h]
        value = max(start, 56 * UNIT // 33 - end, run * UNIT // (run + 1))
        if s:
            value = max(value, 2 * UNIT - end)
        if run >= 2 and runs[label] >= 2:
            value = max(value, min(2 * UNIT - end, 11 * start // 9))
        for r, t, a, b, c, _, _ in SECTORS:
            if (
                runs[label] >= r
                and s >= t
                and end * 1000 <= c * UNIT
                and value * 1000 >= a * end
            ):
                value = max(value, b * start // 1000)
        low[h] = value

    prev, total = 0, low[word[0]]
    for i, h in enumerate(word[1:], 1):
        prev, total = (
            total,
            max(total + low[h], prev + 2 * UNIT if h != word[i - 1] else 0),
        )
    if total > limit:
        return 1

    # A different repeated length can also be the base of a sector.
    spare = limit - sum(low[z] for z in word)
    for h, run in runs.items():
        if run < 2 or h == label:
            continue
        top = low[h] + (spare + amount[h] - 1) // amount[h]
        for z in runs:
            if z == h:
                continue
            if runs[z] >= 2:
                extra = min(2 * UNIT, 20 * start // 9) - low[h] - low[z]
                if extra * min(amount[h], amount[z]) > spare:
                    return 1
            for r, t, a, b, c, _, _ in SECTORS:
                if run < r or adj[h, z] < t or 1000 * top > c * UNIT:
                    continue
                if a * top <= max(2 * UNIT - top, low[z]) * 1000:
                    if (b * low[h] - 1000 * low[z]) * amount[z] > 1000 * spare:
                        return 1

    assert end - start > 1, (word, label, start, end)
    mid = (start + end) // 2
    return exclude(word, label, runs, adj, amount, start, mid, limit) + exclude(
        word, label, runs, adj, amount, mid, end, limit
    )


def placements(k):
    target = Q(k * k, k + 1)
    upper = target + Q(1, 10000)
    assert 2 + Q((k - 2) ** 2, k - 1) > upper
    limit = (upper.numerator * UNIT + upper.denominator - 1) // upper.denominator
    parts = cases = segments = 0
    for word in TEN["patterns"](k - 2):
        parts += 1
        runs = {h: 0 for h in set(word)}
        for h, g in groupby(word):
            runs[h] = max(runs[h], len(list(g)))
        amount = {h: word.count(h) for h in runs}
        adj = {(h, z): 0 for h in runs for z in runs if h != z}
        for i, z in enumerate(word):
            for h in set(word[max(0, i - 1) : i + 2]) - {z}:
                adj[h, z] = max(adj[h, z], TEN["adjoining"](word, i, h))
        for label, m in runs.items():
            cases += 1
            segments += exclude(
                word,
                label,
                runs,
                adj,
                amount,
                m * UNIT // (m + 1),
                (limit + k - 1) // k,
                limit,
            )
    assert parts == {10: 4139, 11: 21146}[k]
    assert (cases, segments) == {10: (17006, 17566), 11: (94827, 99569)}[k]
    print(k + 1, "readings,", cases, "assignments,", segments, "intervals.")


def check():
    for k in (10, 11):
        placements(k)
    for row in TEN["SECTORS"]:
        TEN["certificate"](*row)
    for row in EXTRA:
        certificate(*row)
    print("All ten sector certificates pass.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
