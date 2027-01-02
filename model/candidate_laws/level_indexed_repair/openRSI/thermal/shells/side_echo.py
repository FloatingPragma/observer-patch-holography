"""Distinguish a side return from a new copy. See SIDE_ECHO.md."""

from bz2 import decompress
from collections import Counter
from functools import cache
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "two_postings.py"))
G = run_path(str(HERE / "supplier_dates.py"))
A = run_path(str(HERE / "acquire_side_echo.py"))
D = T["D"]
K, X, Y = 4025, 4433, 4437
LIVE = (4230, 4232, 4236, 4640, 4646, 4650, 4652, 4654)
DIGEST = "e00c252818be212457467bebf6b5c5eeaf649537119a69ddfdac3a48a3187377"


def paths(w, m, b, v, u):
    # First side return u -> v carrying bit b. Is there a path avoiding v?
    src = 5088 if b == 128 else 5084
    i = next(k for k, x in enumerate(w[v]) if x & b and m.get((v, k), (None,))[0] == u)
    first = next(k for k, a in enumerate(w[v]) if a % 8 >= 3 and a & b)
    entry = m[v, first]

    @cache
    def via(z, j):
        if z == src:
            return True, False
        ps = [via(*m[z, n]) for n, a in enumerate(w[z][:j]) if a % 8 >= 3 and a & b]
        assert ps
        return z != v and any(e for e, _ in ps), (z, j) == entry or all(
            f for _, f in ps
        )

    bypass, forced = via(*m[v, i])
    return i, entry[0], bypass, forced


def classify(w, m, arm, mute):
    a, b, c = [u in arm for u in (4230, 4646, 4650)]
    _, payer, can, _ = paths(w, m, 64, X, 4642)
    assert can and payer == (4642 if b else 4646)
    _, payer, can, _ = paths(w, m, 64, Y, 4650)
    assert payer == 4646 and can == (c and not (a or b))
    if mute:
        assert all(not x & 128 for word in w.values() for x in word)
        return
    for v, u, needed in [
        (X, 4642, a or b or c or 4640 in arm),
        (Y, 4650, c or not (a or b)),
    ]:
        i, payer, can, forced = paths(w, m, 128, v, u)
        assert payer == 4646 and not can and forced == needed
        j = next(k for k, a in enumerate(w[v]) if a % 8 >= 3 and a & 128)
        assert any(x % 8 < 3 for x in w[v][j + 1 : i])


def route(w, m, links, fast):
    v = 4433
    # Starting after posting 24 at 4433. Each pair consumes one matched receipt.
    sites = (
        [4433, 4642, 4429]
        + ([] if fast else [4220, 4429, 4640, 4429])
        + [4642, 4861, 4642, 4433]
    )
    step = 23
    inverse = {a: b for b, a in m.items()}
    path = []
    for j, (u, z) in enumerate(zip(sites, sites[1:])):
        if j:
            first = step
            while w[u][first] % 8 >= 3:
                first += 1
            step = first
        assert w[u][step] % 8 < 3 and links[u][w[u][step] % 8] == z
        if w[v][23] & 128:
            assert w[u][step] & 128
        path.append((u, step + 1))
        y, step = inverse[u, step]
        assert y == z
    path.append((v, step + 1))
    return path


def echo(w, m, links, arm, rev, mute):
    fast = 4640 in arm
    assert (w[4429][5] % 8 >= 3) == fast
    assert T["before"](w, m, X, 23)[4429] >= 6
    assert [
        links[4642][j % 8] for j in w[4642][10 : (16 if fast else 17)] if j % 8 < 3
    ] == [4429, 4861, X]
    end = (28 if rev else 27) if fast else 31
    assert m[4642, 10] == (X, 23) and m[X, end - 1] == (4642, 15 if fast else 16)
    sends = [
        j + 1
        for j, v in enumerate(w[X])
        if j >= 23 and v % 8 < 3 and links[X][v % 8] == 4642
    ]
    assert sends[:2] == [24, 30]
    seq = route(w, m, links, fast)
    assert [j for u, j in seq] == [24, 12] + ([] if fast else [8, 14, 10, 6]) + [
        12,
        14,
        10,
        16 if fast else 17,
        end,
    ]
    if mute:
        return
    assert w[X][23] & 128 and w[X][29] & 128
    assert paths(w, m, 128, X, 4642)[0] == end - 1
    assert ((X, 29) in D["ancestors"](w, m, m[X, end - 1], 128)) == (not fast)
    at, rows, _ = G["dates"](w, m, None, filled=arm, triples=20)
    reduce = G["span"](r for _, r in rows)
    for v, p, q, gap in [
        (X, 24, end, 3 if fast else 5),
        (4642, 11, 16 if fast else 17, 2 if fast else 4),
    ]:
        t, x = at(v, p - 1)
        s, y = at(v, q - 1)
        assert s - t == 2 * gap and not reduce(G["plus"](y, x, -1))
    for (u, k), (v, j) in zip(seq, seq[1:]):
        arrival = next(h for h in range(j) if m.get((v, h)) == (u, k - 1))
        assert at(v, arrival)[0] == at(v, j - 1)[0]
        assert not reduce(G["plus"](at(v, arrival)[1], at(v, j - 1)[1], -1))


def calibration(books, prior):
    # Only price equations from the old trials and one pair on the new arm.
    from itertools import pairwise

    def cost(*path):
        return Counter(pairwise(path))

    fast = cost(X, 4642, 4429, 4642, 4861, 4642, X)
    extra = cost(4429, 4220, 4429, 4640, 4429)
    side = cost(X, 4642, X)
    blank = []
    pooled = []
    for (rev, arm), (w, m) in prior.items():
        _, r, t = G["dates"](w, m, None, filled=arm, triples=20)
        pooled.extend(y for u, y in r + t)
        if not arm and not rev:
            blank.extend(y for u, y in r)
    f = G["span"](pooled)
    assert f(fast) and f(extra) and not f(fast + extra) and not f(side)
    w, m = books[False, False, (4640,)]
    assert [m[X, i][0] for i in (26, 27)] == [4642, 4646]
    _, r, _ = G["dates"](w, m, None, filled=[4640], triples=20, indexed=True)
    equation = dict(r)[X, 27]
    f = G["span"](blank + [equation])
    assert not f(fast) and not f(extra) and not f(side)
    print(
        "Old blank plus postings 27 and 28 of the new echo fixes the two added trips."
    )


def spacing(w, m, arm, triples):
    # All pilot dates after the first vary independently. No equal step as input.
    _, rows, _ = G["dates"](w, m, None, filled=arm, triples=triples, free=True)
    omit = {4433, 4437, 4646, 4865, 4642, 4429, 4640, 4220, 4861}
    f = G["span"](r for u, r in rows if u not in omit)
    for i in range(1, triples):
        assert not f({(-1, i): 1, (K, 4224): -i, (4224, K): -i})


def transfer():
    fresh = G["F"]["check"]()
    old = {}
    G["F"]["M"]["archive"](old)
    for (_, arm), (w, m, slots) in fresh.items():
        spacing(w, m, (4650, arm), 30)
    for (_, arm), (w, m) in old.items():
        spacing(w, m, (arm,), 30)
    assert len(fresh) == len(old) == 4
    print(
        "Period = round trip via 4224. All 19 intervals on 512 cases and 29 on each longer trial."
    )


def check():
    raw = decompress(A["FILE"].read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    assert sha256((HERE / "SIDE_ECHO_PLAN.md").read_bytes()).hexdigest() == A["PLAN"]
    sink, links, hand, _, loads, menu, _ = A["A"]["R"]["A"]["load"]()
    books = {}
    old = decompress(D["A"]["FILE"].read_bytes())
    assert sha256(old).hexdigest() == D["DIGEST"]
    prior = {}
    erased = {}
    for (mute, rev), row in zip(
        product((False, True), repeat=2), json.loads(raw), strict=True
    ):
        assert row[:4] == [474962, mute, rev, [6278, 5382, 894, 5084, 5088]]
        slots = {
            u: sorted((v for v in a if v != sink), reverse=rev)
            for u, a in links.items()
        }
        bits = dict(zip(row[3], (1, 2, 4, 8, 0 if mute else 16), strict=True))
        base = {u: [int(u not in loads), hand[u], bits.get(u, 0)] for u in links}
        lane = 0
        for g, log in zip(
            [menu["low"]] + [Counter(g) for g in A["A"]["R"]["common"]()],
            row[4],
            strict=True,
        ):
            _, _, lane = D["replay"](links, slots, base, g, log, lane)
        vacant = {u for u, s in base.items() if not s[0]}
        assert len(vacant) == 59 and set(LIVE) <= vacant
        assert {u for u, s in base.items() if s[2] & 24} == (
            {5084} if mute else {5084, 5088}
        )
        early = T["reduced"](base, links, slots, vacant, 20)[2]
        assert vacant & early.keys() == set(LIVE)
        if not mute:
            trial = json.loads(old)[int(rev)]
            assert trial[:5] == row[:5]
            for n, arm, posts in trial[5]:
                if n != 60:
                    continue
                state = {u: s.copy() for u, s in base.items()}
                for u in arm:
                    state[u][0] = 1
                w, m, _ = D["replay"](links, slots, state, {K: n}, posts, 1, 40)
                prior[rev, tuple(arm)] = w, m
        debt = Counter()
        prefix = {}
        for flag in product((False, True), repeat=8):
            arm = tuple(u for u, t in zip(LIVE, flag, strict=True) if t)
            w, m, _, need = T["reduced"](base, links, slots, arm, 20)
            debt[need] += 1
            classify(w, m, arm, mute)
            if not mute:
                spacing(w, m, arm, 20)
            if not {4230, 4646, 4650}.intersection(arm):
                echo(w, m, links, arm, rev, mute)
                main = tuple(v for v in arm if v in A["A"]["INNER"])
                for u, k in ((X, 27 if rev else 26), (4642, 15 if rev else 14)):
                    assert w[u][:k] == prefix.setdefault(u, w[u][:k])
                assert D["measure"](w, m, links, slots, mute, main) == (
                    [10, 9] if mute else [10, 14, 9, 18]
                )
            if arm in [(), (4232,), (4640,)]:
                books[rev, mute, arm] = w, m
        assert debt == {29: 64, 30: 176, 31: 16}
        for (budget, arm), (n, load, posts) in zip(
            A["settings"](), row[5], strict=True
        ):
            assert budget == n and load == arm
            state = {u: s.copy() for u, s in base.items()}
            for u in arm:
                state[u][0] = 1
            w, m, _ = D["replay"](links, slots, state, {K: n}, posts, 1, 40)
            assert (w, m) == books[rev, mute, tuple(arm)]
            stripped = {u: bytes(x & ~128 for x in word) for u, word in w.items()}
            assert stripped == erased.setdefault((rev, tuple(arm)), stripped)
        blank, slow, fast = [books[rev, mute, a][0] for a in ((), (4232,), (4640,))]
        assert blank[X] == slow[X]
        for u, k in [(X, 28 if rev else 27), (4642, 16 if rev else 15)]:
            assert (
                next(j + 1 for j, (a, b) in enumerate(zip(slow[u], fast[u])) if a != b)
                == k
            )
    assert len(prior) == 16
    calibration(books, prior)
    transfer()
    print(
        "256 loads x two priorities. Bit 16 returns through both junctions. Bit 8 can bypass."
    )
    print(
        "Same pilot dates. Echo posting 31 versus 27 or 28. Grouped pilot gaps 5 versus 3."
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()
