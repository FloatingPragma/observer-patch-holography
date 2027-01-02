"""Replay the reversal with unchanged first suppliers. See FIXED_SUPPLIERS.md."""

from bz2 import decompress
from collections import Counter
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE / "two_orders.py"))
F, A = M["F"], M["A"]
S, T, L, R, U = A["FIXED"]
K = A["K"]
AC, BC = 4230, 4646
SITES = [5132, T, 4478, 3982, S]
DIGEST = "d815500bf925980abfca639da8c4d1b354313cdc086de2eb7557056c0081ba21"
ROUTES = {
    (S, L): (S, 4029, 4230, 4439, L),
    (S, R): (S, 4029, 3830, 3637, 3828, 3635, 3826, 4025, 4224, R),
    (S, U): (S, 4029, 4230, 4439, U),
    (T, L): (T, 5317, 5088, 4865, 4646, 4437, L),
    (T, R): (T, 5317, 5088, 4865, 4646, R),
    (T, U): (T, 5317, 5088, 4869, 5092, 4871, U),
}


def boundary(w, matched, edge, bit, home):
    # The most recent dispatch from home on EVERY marked route.
    todo = [edge]
    seen = set()
    while todo:
        u, i = todo.pop()
        if (u, i) in seen:
            continue
        seen.add((u, i))
        if u == home:
            continue
        earlier = [
            matched[u, j] for j, x in enumerate(w[u][:i]) if x % 8 >= 3 and x & bit
        ]
        assert earlier
        todo.extend(earlier)
    return {j for v, j in seen if v == home}


def forwarding(w, matched, links, src, u, bit):
    word = []
    eighth = 0
    path = ROUTES[src, u]
    for x, y in zip(path[1:-1], path[2:], strict=True):
        i = M["first"](w, x, bit)
        h, j = matched[y, M["first"](w, y, bit)]
        assert h == x and j > i and links[x][w[x][j] % 8] == y
        word.append(tuple(links[x][a % 8] for a in w[x][i : j + 1] if a % 8 < 3))
        if (x, y) == (4646, 4433):
            eighth = sum(v % 8 == links[x].index(y) for v in w[x][: j + 1])
    return tuple(word), eighth


def alternatives(w, matched, links, arm):
    # Two fitted calculations. Neither claims to date the other payments.
    ac = arm == AC
    work = []
    by_number = []
    for u in (L, R, U):
        s, e = forwarding(w, matched, links, S, u, 128)
        t, f = forwarding(w, matched, links, T, u, 16)
        assert not e and (f == 8) == (u == R and not ac)
        if u == R:
            assert t[-1] == ((4865, 4437, 4433) if ac else (4437, 4433))
        if u == U:
            assert s == ((3830, 4230), (4027, 4439), (4650, 4652))
            assert t == ((5550, 5088), (4865, 5317, 4869), (5092,), (4871,), (4652,))

        def cost(word):
            return sum(map(len, word))

        a = cost(s)
        b = cost(t)
        assert sum(
            pays.count(4433)
            for x, pays in zip(ROUTES[T, u][1:-1], t, strict=True)
            if x == 4646
        ) == int(u == R)
        work.append(2 * (a - b - 10 * (u == R)) + (3 if ac else 5))
        by_number.append((len(s) + 1, len(t) + 1 + 8 * (f == 8) - (0 if ac else 3)))
    assert work == ([-3, 1, -1] if ac else [1, -1, 1])
    assert by_number == ([(4, 6), (9, 5), (4, 6)] if ac else [(4, 3), (9, 10), (4, 3)])


def trace(w, matched, slots, links, active, arm):
    bits = [(T, 16, 3, 5317)]
    if active:
        bits.insert(0, (S, 128, 4, 4029))
    # Cut before either emission. Only the six local operations matter.
    early = 3 + slots[4437].index(4646)
    predicts = BC if any(x % 8 == early for x in w[4437][:6]) else AC
    assert predicts == arm
    assert matched[4865, 0][0] == (5084 if arm == AC else 4646)
    first_issue = next(i for i, x in enumerate(w[5088]) if x % 8 < 3)
    assert first_issue == (1 if arm == AC else 2)
    if active:
        alternatives(w, matched, links, arm)
    for src, bit, j, v in bits:
        assert [links[src][x % 8] for x in w[src][: j + 1] if x % 8 < 3][-1] == v
        assert sum(x % 8 < 3 for x in w[src][: j + 1]) == 2
        assert w[src][j] % 8 == links[src].index(v)
        assert w[src][j] >> 3 == bit >> 3
        past = M["ancestors"](w, matched, src, j)
        assert past[4437] >= 6 and past[4865] and past[5088] > first_issue
    result = []
    for u in (L, R, U):
        pos = []
        for src, bit, j, v in bits:
            i = M["first"](w, u, bit)
            h, k = matched[u, i]
            seen = F["ancestors"](w, matched, (h, k), bit)
            assert boundary(w, matched, (h, k), bit, src) == {j}
            assert {p for a, p in seen if a == src} == ({2, 4} if src == S else {3})
            if src == S:
                # S previously left for 4033 and returned before the common dispatch.
                assert matched[S, 3][0] == 4033
                assert w[4033][matched[S, 3][1]] & bit
                assert links[S][w[S][2] % 8] == 4033
            feedback = {x for x, y in seen} & {L, R, U}
            assert feedback == ({L} if u == U and src == S and arm == AC else set())
            assert M["first_routes"](w, matched, u, bit, src) == {ROUTES[src, u]}
            pos.append(i)
        if active:
            s, t = pos
            assert (s < t) == ((predicts == AC) == (u != R))
            assert any(x % 8 < 3 for x in w[u][min(pos) + 1 : max(pos)])
            result.append((s + 1, t + 1))
        else:
            assert not any(x & 128 for x in w[u])
    return result


def check():
    raw = decompress((HERE / "fixed_suppliers.json.bz2").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    assert (
        sha256((HERE / "FIXED_SUPPLIERS_PLAN.md").read_bytes()).hexdigest()
        == A["SECOND"]
    )
    sink, links, hand, _, loads, menu, _ = A["R"]["A"]["load"]()
    records = {}
    common = {}
    for (mute, rev), row in zip(
        product((False, True), repeat=2), json.loads(raw), strict=True
    ):
        assert row[:4] == [533557, mute, rev, SITES]
        slots = {
            u: sorted((v for v in adj if v != sink), reverse=rev)
            for u, adj in links.items()
        }
        bits = dict(zip(SITES, (1, 2, 4, 8, 0 if mute else 16), strict=True))
        base = {u: [int(u not in loads), hand[u], bits.get(u, 0)] for u in links}
        lane = 0
        grants = [menu["low"]] + [Counter(g) for g in A["R"]["common"]()]
        for g, log in zip(grants, row[4], strict=True):
            w, _, lane = F["replay"](links, slots, base, g, log, lane)
            assert set(w).isdisjoint((S, T, U, L))
            assert not any(x & (128 + 16) for x in w.get(R, []))
        vacant = {u for u, s in base.items() if s[0] == 0}
        assert len(vacant) == 59 and A["NEAR"] <= vacant
        original = {}
        for (n, load), (a, b, posts, inputs) in zip(
            A["settings"](vacant, True), row[5], strict=True
        ):
            assert n == a and b == load
            arm = load[0]
            state = {u: s.copy() for u, s in base.items()}
            for u in load:
                assert state[u][0] == 0
                state[u][0] = 1
            w, matched, _ = F["replay"](links, slots, state, {K: n}, posts, 1, 60)
            assert sum(x % 8 < 3 for x in w[K]) == 90
            assert set(w).isdisjoint(vacant - A["NEAR"])
            assert (posts, inputs) == original.setdefault(arm, (posts, inputs))
            fields = dict(zip(A["FIXED"], inputs, strict=True))
            M["check_fields"](w, slots, fields)
            for u, k in [(S, 5), (T, 4), (U, 3)]:
                pr = M["prefix"](w, fields, u, k)
                assert pr == common.setdefault((mute, rev, u), pr)
            wiped = {u: bytes(x & ~128 for x in word) for u, word in w.items()}
            assert wiped == common.setdefault(("mute", rev, arm), wiped)
            pos = trace(w, matched, slots, links, not mute, arm)
            if not mute:
                expected = (
                    [(23, 25), (50, 45) if rev else (49, 46), (4, 6)]
                    if arm == AC
                    else [(25, 23), (50, 53) if rev else (49, 53), (6, 4)]
                )
                assert pos == expected
                records[rev, arm] = (w, matched, slots)
                if n == 90 and len(load) == 2:
                    print("reverse", rev, "load", arm, "S,T postings", pos)
    return records


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()
