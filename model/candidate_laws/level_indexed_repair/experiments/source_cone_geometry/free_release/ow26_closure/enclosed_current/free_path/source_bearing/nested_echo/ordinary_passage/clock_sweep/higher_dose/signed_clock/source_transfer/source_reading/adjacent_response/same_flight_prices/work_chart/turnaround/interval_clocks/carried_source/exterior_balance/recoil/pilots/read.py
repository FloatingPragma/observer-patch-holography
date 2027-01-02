"""Reconcile repeated radar turns, then ask what can follow the first recoil."""

from collections import Counter
from fractions import Fraction as F
from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RECOIL = run_path(str(HERE.parent / "read.py"))
BAL = RECOIL["BALANCE"]
B = BAL["B"]


def records():
    RECOIL["check"]()
    previous = BAL["archived"](HERE.parents[2] / "books.json.gz")
    actual = BAL["archived"](HERE.parents[1] / "books.json.gz")
    _, _, roster, sink, _ = B["F"]["F"]["PRIOR"]["input_opening"]()
    for extra in (previous["enrolled"], actual["roster"]):
        B["R"]["register"](roster, extra)
    price = B["P"]["D"]["PRICE"]
    source, _, _, _, first, _ = price["P"]["inputs"]()
    panel = source["panels"]["97"]
    opening = (
        panel["source"],
        panel["trials"][price["F"]["WEAK"]]["books"],
        first["books"]["97"]["flights"]["0"],
        previous["science"],
    )
    words = {h: B["local"](opening, h) for h in roster}

    def read(h, tape):
        return [(-1 if o < 3 else 1) * roster[h][o >= 3][o % 3] for o in tape]

    prefix = {h: read(h, words[h]) for h in (16, 33)}
    assert (len(prefix[16]), len(prefix[33])) == (172, 108)
    tests = []
    for arms in actual["cuts"].values():
        for run in arms.values():
            for owner, trial in run["probes"].items():
                probe = trial["books"]
                end = {h: prefix[h] + read(h, B["local"]((probe,), h)) for h in prefix}
                tests.append((int(owner), end))
    assert Counter(who for who, _ in tests) == {7: 10, 52: 10}
    return prefix, tests, words, roster, sink


def links(words, roster, sink):
    """All causal constraints on the two readers from shared tickets and local order."""
    graph = TopologicalSorter()
    tx, rx = {}, {}
    for u, word in words.items():
        c = Counter()
        for i, o in enumerate(word, 1):
            v = roster[u][o >= 3][o % 3]
            c[o] += 1
            event = u, i
            graph.add(event)
            if i > 1:
                graph.add(event, (u, i - 1))
            if v == sink:
                continue
            key = (u, v, c[o]) if o < 3 else (v, u, c[o])
            ledger = tx if o < 3 else rx
            assert key not in ledger
            ledger[key] = event
    assert tx.keys() == rx.keys()
    pred = {rx[k]: v for k, v in tx.items()}
    for e, a in pred.items():
        graph.add(e, a)
    direct = {(a, e) for e, a in pred.items() if {e[0], a[0]} == {16, 33}}
    latest = {}
    orders = set()
    for u, i in graph.static_order():
        t = latest.get((u, i - 1), {16: 0, 33: 0}).copy()
        if (u, i) in pred:
            prior = latest[pred[u, i]]
            for h in t:
                t[h] = max(t[h], prior[h])
        if u in t:
            t[u] = i
            v = 16 if u == 33 else 33
            if t[v]:
                orders.add(((v, t[v]), (u, i)))
        latest[u, i] = t
    assert len(direct) == 46 and len(orders) == 274
    return direct, orders


def contexts(tape, i, j):
    return [tuple(tape[max(0, k - 3) : k]) for k in range(i + 1, j + 1)]


def pilots(prefix, direct):
    def turn(u, v, i, j):
        assert ((u, i), (v, j)) in direct and ((v, j + 1), (u, i + 1)) in direct
        return contexts(prefix[u], i, i + 1), contexts(prefix[v], j, j + 1)

    for i, j in ((24, 7), (84, 43), (144, 85)):
        assert turn(16, 33, i, j) == ([(29, -33, 33)], [(-52, 16, -16)])
    for i, j in ((62, 114), (80, 138)):
        assert turn(33, 16, i, j) == ([(52, -16, 16)], [(29, 33, -33)])
    # A clock determined by the three entries BEFORE the gap fails.
    assert {
        ((16, i), (33, j)) for i, j in ((24, 7), (30, 9), (84, 43), (90, 47))
    } <= direct
    assert contexts(prefix[16], 23, 29) == contexts(prefix[16], 83, 89)
    assert contexts(prefix[33], 6, 8) == contexts(prefix[33], 42, 44)
    # A prior pair straddling the five recorded gaps at 16.
    assert {((33, 86), (16, 145)), ((16, 150), (33, 87))} <= direct


# A feasibility certificate chosen with the return durations in view.
# Defaults are one. The first mark has arbitrary date at each observer.
PRICES = {
    (16, (-33, -7, 33)): 21,
    (16, (-33, 7, 29)): 10,
    (16, (-33, 7, 33)): 28,
    (16, (-33, 29, 33)): 29,
    (16, (-29, -33, 29)): 4,
    (16, (-29, -33, 33)): 27,
    (16, (-29, 29, 33)): 2,
    (16, (-7, -29, 7)): 18,
    (16, (-7, 7, -29)): 17,
    (16, (-7, 7, 29)): 17,
    (16, (-7, 7, 33)): 16,
    (16, (-7, 29, 33)): 26,
    (16, (-7, 33, -29)): 18,
    (16, (7, -33, 29)): 4,
    (16, (7, -29, 7)): 37,
    (16, (7, 33, -7)): 54,
    (16, (29, -33, -7)): 12,
    (16, (29, -33, 33)): 33,
    (16, (29, -29, 7)): 27,
    (16, (29, -29, 33)): 35,
    (16, (29, -7, 7)): 8,
    (16, (29, 33, -33)): 57,
    (16, (33, -33, -7)): 12,
    (16, (33, -29, -33)): 56,
    (16, (33, -7, 29)): 2,
    (33, (-54, -52, 16)): 63,
    (33, (-54, 16, -52)): 3,
    (33, (-52, -16, 52)): 11,
    (33, (-52, 16, -16)): 9,
    (33, (-52, 52, 54)): 4,
    (33, (-16, -54, 16)): 22,
    (33, (16, -54, 16)): 31,
    (33, (16, -54, 52)): 5,
    (33, (16, -52, 16)): 29,
    (33, (16, -52, 54)): 5,
    (33, (16, -16)): 9,
    (33, (16, -16, 16)): 45,
    (33, (16, -16, 54)): 43,
    (33, (52, -54, 16)): 44,
    (33, (52, -54, 54)): 27,
    (33, (52, -16, 16)): 81,
    (33, (54, -52, 16)): 29,
    (33, (54, -52, 52)): 5,
    (33, (54, -16, -54)): 23,
    (33, (54, -16, 16)): 81,
}


def date(book, h, i, prices):
    return (40 if h == 33 else 0) + sum(
        prices.get((h, k), 1) for k in contexts(book[h], 1, i)
    )


def repeat(prefix, end):
    assert end[33][108:111] == [16, -16, 16]
    assert end[16][172:180] == [7, -33, 33, -7, 7, -29, 29, -33]
    assert end[33][105:111] == prefix[33][81:87] and end[33][104] != prefix[33][80]
    assert end[16][173:180] == prefix[16][143:150] and end[16][172] != prefix[16][142]
    assert contexts(end[33], 110, 111) == contexts(prefix[33], 86, 87)
    assert contexts(end[16], 175, 180) == contexts(prefix[16], 145, 150)


def collision(w):
    # Unit incident rapidity log(3), compound rapidity log(w).
    def cs(t):
        return (t + 1 / t) / 2, (t - 1 / t) / 2

    E, p = cs(F(3))
    g, u = cs(w)
    H = p * g / u - E
    e, q = cs(w * w / 3)
    G, V = cs(w * w)
    assert H > 1 and q < 0 and (E + H, p) == (e + H * G, q + H * V)
    assert E * 12 / p == 15
    # Find the proper storage for the 52 return. The 7 wait is already priced.
    speed = -q / e
    h52 = (81 - 15 - 12 / speed) / (g + u / speed)
    x = 12 + 9 * u
    t7 = 15 + 9 * g + x / speed
    assert h52 > 0 and 15 + g * h52 + (12 + u * h52) / speed == 81
    if w == F(51, 50):
        # Controlled exception. After reunion give 16 a boost towards 33.
        gamma, momentum = cs(F(3, 2))
        free = (G - V) * 45 - x - x / speed
        assert 0 < free < 21
        dt = 45 * G - x / speed - 21 * gamma
        dx = x + 45 * V - 21 * momentum
        assert dt > dx > 0
    else:
        # In these two fits even news sent immediately at reunion arrives too late.
        assert (G - V) * 45 < x + x / speed
    return H, h52, t7


def check():
    prefix, tests, *w = records()
    direct, orders = links(*w)
    pilots(prefix, direct)
    assert sum(map(len, w[0].values())) == 7794

    def before(e):
        return date(prefix, *e, PRICES)

    assert all(before(b) - before(a) == 12 for a, b in direct)
    assert all(before(b) - before(a) >= 12 for a, b in orders)
    assert before((16, 150)) - before((16, 145)) == 21
    assert before((33, 87)) - before((33, 86)) == 45
    assert before((33, 63)) - before((33, 62)) == 81
    assert before((16, 115)) - before((16, 114)) == 57
    for buyer, end in tests:
        if buyer == 7:
            repeat(prefix, end)
        else:
            assert end[33][108:111] == [52, -16, 16]
            assert end[16][172:174] == [33, -33]
    cases = [collision(w) for w in (F(3, 2), F(4, 3), F(51, 50))]
    assert cases[0] == (F(9, 5), 9, 81) and cases[1][0] == F(65, 21)
    assert len({r[2] for r in cases}) == 3
    for H, h52, t7 in cases:
        prices = {**PRICES, (16, (-29, 33, -33)): h52, (16, (7, -33, 33)): t7}
        for k in ((-29, 33, -33), (7, -33, 33)):
            assert k not in contexts(prefix[16], 1, 172)
        for buyer, end in tests:

            def delta(h, i, j):
                return date(end, h, j, prices) - date(end, h, i, prices)

            if buyer == 52:
                assert date(end, 33, 109, prices) > before((16, 172)) + 12
                assert delta(33, 109, 110) == 1
                assert date(end, 16, 173, prices) - date(end, 33, 110, prices) == 15
                assert delta(33, 110, 111) == 81 and delta(16, 173, 174) == h52
            else:
                assert date(end, 16, 173, prices) > before((33, 108)) + 12
                assert delta(16, 173, 174) == 1
                assert date(end, 33, 109, prices) - date(end, 16, 174, prices) == 15
                assert delta(16, 174, 175) == t7 and delta(33, 109, 110) == 9
                assert delta(16, 175, 180) == 21 and delta(33, 110, 111) == 45
        print("First reunions only. H, wait at 16, round trip at 16:", H, h52, t7)
    # Minimize the necessary mass at k=24/45 using exact rational bounds.
    a = F(7, 15)

    def slope(q):
        return a * (q**3 + q**2 + 2 * q) - 3 * q - 1

    lo, hi = F(3, 2), F(2)
    assert a * lo**2 > 1 and slope(lo) < 0 < slope(hi)
    for _ in range(32):
        mid = (lo + hi) / 2
        if slope(mid) > 0:
            hi = mid
        else:
            lo = mid
    assert (lo - 1) ** 2 * (lo + 1) / (a * hi**2 - 1) > F(34305, 10000)
    print("46 prior links, 274 causal bounds, 20 first returns, 10 later comparisons.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
