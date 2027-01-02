"""Full 843 receipt comparison with or without transfer over handoffs."""

from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
DIGEST = "41a447d7320e588fef0edea809caa37c720a545fbd039e1ccd41b1b67584adf3"
A, B = 381, 2013


def read(rev, rows, paths, links):
    assert len(paths) == 23
    posts = {}
    for u, start, text in rows:
        w = bytes.fromhex(text)
        assert start >= 4 and all(b >> 3 == 31 and b % 8 <= 5 for b in w)
        # Name each intake by sender in ascending order on both priorities.
        posts[u] = "".join(
            str(8 - j if rev and j >= 3 else j) for j in (b % 8 for b in w)
        )
    assert set(posts) == {A, B}
    result = {A: {}, B: {}}
    for k, path in enumerate(paths, 1):
        for h, u in enumerate(path):
            if u in result:
                j = 4 + 2 * len(result[u])
                assert 0 < h < len(path) - 1
                assert int(posts[u][j]) == 3 + sorted(links[u]).index(path[h - 1])
                assert int(posts[u][j + 1]) == links[u].index(path[h + 1])
                result[u][k, h] = posts[u][j - 4 : j + 3]
    for u in result:
        assert len(posts[u]) == 4 + 2 * len(result[u])
    return result


def blocks(copy, u, lo, hi, m):
    visits = list(copy[u])
    return [copy[u][t][-m - 3 :] for t in visits[visits.index(lo) : visits.index(hi)]]


def evidence(x, y):
    assert [list(map(len, s.values())) for s in (x, y)] == [[26, 16], [35, 17]]
    for s, expected in [(x, {7: "BAAA", 8: "AAABBB"}), (y, {4: "BBABBB"})]:
        arrivals = sorted((t, "A" if u == A else "B") for u in s for t in s[u])
        words = {
            i: "".join(c for (k, h), c in arrivals if k == i) for i in range(1, 23)
        }
        assert {k: w for k, w in words.items() if len(set(w)) == 2} == expected

    # A single-copy obstruction using one entry before each starting receipt.
    assert (
        blocks(y, B, (8, 252), (11, 326), 1)
        == blocks(y, B, (11, 342), (18, 56), 1)
        == ["1523"]
    )
    assert (7, 306) < (8, 252) < (11, 326) < (13, 108)
    assert (11, 342) < (13, 108) < (16, 1244) < (18, 56)
    turn = ["1523", "2304", "0415"]
    assert blocks(y, A, (7, 306), (13, 108), 1) == ["0415"] + turn
    assert blocks(y, A, (13, 108), (16, 1244), 1) == turn * 3

    # B's matching interval crosses the funding boundary on X.
    assert (
        blocks(x, B, (17, 382), (23, 38), 3)
        == blocks(y, B, (23, 472), (23, 484), 3)
        == ["152403"]
    )
    assert x[B][17, 382] != y[B][23, 472]
    assert (
        blocks(x, A, (19, 188), (19, 190), 3)
        == blocks(x, A, (23, 102), (23, 104), 3)
        == ["051423"]
    )
    assert blocks(y, A, (23, 288), (23, 832), 3) == ["041523"]
    assert (17, 382) < (19, 188) < (19, 190) < (23, 38)
    assert 288 < 472 < 484 < 832


def separations(copies, m, cost, default, rates, origins, equal):
    out = []

    def price(s, u, t):
        return cost[u].get(s[u][t][-m - 3 :], default)

    x, y = copies
    assert (price(x, A, (23, 102)) == price(y, A, (23, 288))) == equal
    for s, rate, origin in zip(copies, rates, origins, strict=True):
        visits = []
        for u in (A, B):
            tick = 0 if u == A else origin
            for t in s[u]:
                visits.append((t, tick))
                if len(s[u][t]) == 7:
                    duration = price(s, u, t)
                    assert duration > 0
                    tick += duration * (1 if u == A else rate)
        dates = [z for t, z in sorted(visits)]
        out.extend(v - u for u, v in zip(dates, dates[1:]))
    assert len(out) == 92
    return out


def near(copies, n):
    # Two earlier entries, with the extra equality at A.
    a = 11 * n - 7
    prices = {
        A: {
            "52403": 3,
            "52404": 4,
            "41523": a,
            "52304": 4,
            "30415": a,
            "52305": 22 * n + 22,
            "30514": 3,
            "51423": a,
            "42305": 3,
            "42304": 19,
            "30515": 33 * n - 12,
        },
        B: {
            "32405": 9,
            "42305": 33 * n - 14,
            "42303": 22 * n - 12,
            "31524": 22 * n + 19,
            "52403": 11 * n + 1,
            "31523": 11 * n + 10,
            "41523": 77 * n + 38,
            "41524": 44 * n + 22,
        },
    }
    return separations(copies, 2, prices, 1, [1, 1 - Q(1, n)], [2, 22 * n - 6], True)


def witnesses(copies):
    # Multiply each separation by n. The result is quadratic by construction.
    for a, b, c in zip(*(near(copies, n) for n in (1, 2, 3)), strict=True):
        p = Q(3 * c - 4 * b + a, 2)
        q = 2 * b - a - 3 * p
        r = a - p - q
        assert r >= -117 and ((p == 0 and q >= 1) or (p >= 1 and q >= -10))
    # Fixed origins and positive prices. Every separation is affine in the rate.
    short = {
        A: {
            "52403": 9,
            "52404": 13,
            "41523": 112,
            "52304": 20,
            "30415": 84,
            "52305": 278,
            "30514": 27,
            "42305": 9,
            "42304": 157,
            "30515": 324,
        },
        B: {
            "32405": 27,
            "42305": 342,
            "42303": 213,
            "31524": 254,
            "52403": 63,
            "31523": 153,
            "41523": 735,
            "41524": 431,
        },
    }
    long = {
        A: {
            "5152403": 18,
            "3152404": 25,
            "4152304": 31,
            "5230415": 139,
            "3041523": 63,
            "4152305": 42,
            "3051423": 63,
            "5142305": 18,
            "4230514": 59,
            "5142304": 40,
            "4230515": 132,
        },
        B: {
            "4132405": 43,
            "5142305": 261,
            "5142303": 224,
            "3031524": 12,
            "3152403": 112,
            "4031523": 118,
            "4031524": 263,
            "3041523": 845,
            "3041524": 450,
        },
    }
    for m, prices, default, origins, equal in [
        (2, short, 3, [6, 48], False),
        (4, long, 6, [12, 158], True),
    ]:
        for r in (Q(99, 100), Q(101, 100)):
            assert (
                min(separations(copies, m, prices, default, [r, r], origins, equal)) > 0
            )


def check():
    raw = decompress((HERE / "intervening.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    old = run_path(str(HERE / "receiver_843.py"))
    full = decompress((HERE / "receiver_843.json.gz").read_bytes())
    assert sha256(full).hexdigest() == old["DIGEST"]
    _, links, _, _, _ = old["R"]["read"]()
    for rev, (flag, trials) in zip((False, True), json.loads(raw), strict=True):
        assert rev == flag
        copies = []
        for (u, rows), (source, paths) in zip(trials, json.loads(full), strict=True):
            assert u == source
            copies.append(read(rev, rows, paths, links))
        evidence(*copies)
        witnesses(copies)
    print(
        "94 receipts, both priorities. Two earlier signs suffice. Four rescue equality at either rate orientation."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
