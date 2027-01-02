"""Check enclosed balances and a driven control on the 192 shell exposures."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import pairwise, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
H = run_path(str(HERE / "headline.py"))
FALL = run_path(str(HERE.parents[1] / "phase_marks/fall.py"))
E = FALL["E"]
S, DOORS = H["S"], H["D"]
SHA = "524cd66d2fde74619ebc322d0f2f0a3bbd6e9504af5a5c301a29a76c96b2619a"
PRICE = cache(FALL["minimum_gaps"])


def replenish(key, active, funds):
    """Supply only the deficit of each visit, keeping all admissions local."""
    rev = key[0]
    hand = dict(zip(DOORS, S["START"][key[3]], strict=True))
    credit, left = Counter(), Counter(funds)
    raw = {u: bytearray() for u in DOORS}
    stock = defaultdict(list)
    blank = False
    while any(left.values()) or any(credit.values()):
        queue = []
        paid = 0
        for u, doors in DOORS.items():
            if (u in H["LEFT"]) != active:
                continue
            assert 0 <= credit[u] <= 3
            add = min(left[u], 3 - credit[u])
            left[u] -= add
            credit[u] += add
            for _ in range(credit[u]):
                v = doors[hand[u]]
                raw[u].append(hand[u])
                hand[u] = (hand[u] + 1) % 3
                credit[u] -= 1
                stock[u].append(1 + credit[u])
                paid += 1
                if v:
                    queue.append((u, v))
        for u, v in sorted(queue, reverse=rev):
            raw[v].append(3 + S["SLOTS"][rev, v].index(u))
            credit[v] += 1
            stock[v].append(1 + credit[v])
        assert paid or not blank
        blank, active = not paid, not active
    return list(hand.values()), [w.hex() for w in raw.values()], stock


def read(key, words, stock, funds):
    w = E["T"]["decode"](key, words)
    u = max(funds, key=funds.get)
    path = (19, 8, u) if u in (3, 21) else (40, 23, u)
    leaf, relay, _ = path
    receipts = [i for i, v in enumerate(w[leaf]) if v > 0]
    cuts = [j for j, i in enumerate(receipts, 1) if w[leaf][i + 1] == -relay]
    cuts.append(len(receipts))
    spans = [E["window"](w, path, a, b) for a, b in pairwise(cuts)]
    assert all(a < b for a, b in spans)
    assert all(b < c for (_, b), (c, _) in pairwise(spans))
    first, last = spans[0][0], spans[-1][1]
    # Each donor visits once and can receive at most twice in the first two
    # half-services. Both actual schedules have delivered all funds by then.
    assert 7 <= first <= 28
    f = funds[u]
    net = 0
    answers = []
    for i, v in enumerate(w[u], 1):
        net += 1 if v > 0 else -1
        if first <= i <= last:
            assert f + net >= 0
            answers.append((1 + f + net, v))
    assert net == -f and len(set(answers)) == len(answers)
    assert f - 9 <= answers[0][0] < f
    alt = list(zip(stock[u], w[u], strict=True))
    assert alt[first - 1][0] <= 4 and len(set(alt)) == 8
    assert max(len(set(alt[a - 1 : b])) for a, b in spans) == 6
    return f, (
        len(spans),
        len(answers),
        sum(b - a + 1 for a, b in spans),
        sum(PRICE(b - a) for a, b in spans),
    )


def whole(n, rho):
    """MANY, linear weights. The first term suffices in both endpoint tests."""
    w = {j: (n - j) * (1 + Q(9, 10 * j)) for j in range(1, n + 1)}
    w[0] = 2 * w[1] - w[2]
    w[-1] = 2 * w[0] - w[1]
    for j in range(n):
        assert w[j - 1] - w[j] >= w[j] - w[j + 1] >= 0
    for m in range(1, n + 1):
        assert all(Q(10 * m, 10 * m + 9) * w[j] >= n - j for j in (m - 1, m))
    area = w[-1] / 2 + sum(w[j] for j in range(n))
    return 2 * (n * n - area) / (n + 2 * w[-1] * rho / (1 - rho))


def check():
    runs = H["R"]["read"](HERE / "records.json.gz", SHA)
    assert [r[0] for r in runs] == [
        [rev, 0, 0, cmd, 113, 118] for rev, cmd in product((False, True), (0, 1))
    ]
    results = defaultdict(list)
    for key, *rows in runs:
        assert [r[0] for r in rows] == list(H["exposures"]())
        lanes = {False, True}
        pairs = zip(rows[::2], rows[1::2], strict=True)
        for (joint, hand, words), (split, h2, w2) in pairs:
            assert joint[:-1] == split[:-1] and (joint[-1], split[-1]) == (-1, 2)
            assert (hand, words) == (h2, w2)
            source, _ = H["observe"](key[0], words)
            assert source == joint[:-1]
            x, y, h, k = map(int, source)
            funds = {3: x - h, 21: h, 10: y - k, 38: k}
            controls = {a: replenish(key, a, funds) for a in lanes}
            lanes = {a for a in lanes if controls[a][:2] == (hand, words)}
            assert len(lanes) == 1
            f, data = read(key, words, controls[next(iter(lanes))][2], funds)
            results[f].append(data)
    assert set(results) == {936, 728, 624}
    for f, count, n, top, lo, hi, separate, exact, noisy in (
        (936, 68, 1686, 1776, 1252, 1464, 928, 1666, 1495),
        (728, 60, 1390, 1636, 997, 1350, 735, 1371, 1230),
        (624, 56, 1242, 1566, 866, 1297, 635, 1223, 1097),
    ):
        assert len(results[f]) == 32
        counts, totals, inside, costs = zip(*results[f], strict=True)
        assert set(counts) == {count}
        assert (min(totals), max(totals), min(inside), max(inside)) == (n, top, lo, hi)
        assert separate < min(costs) < separate + 1
        assert exact < whole(n, 0) < exact + 1
        assert noisy < whole(n, Q(1, 50)) < noisy + 1
        print(f, "units,", count, "windows, costs above", separate, exact, noisy)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
