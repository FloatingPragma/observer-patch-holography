"""Exact replay of the sector price implications in SECTOR_RACES.md."""

from collections import Counter, defaultdict
from itertools import pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "sector_pairs.py"))
E = S["OBS"] / "echoes" / "parallel"
A, B, W = 5170, 4720, 4300
MENU = ((A, 1), (A, 4), (B, 1), (W, 1))
RAW = "6bee0a1d606f635cb033e6c85732f8ceebf1f354516786f78614f939254a2202"
STEPS = "33bce5d983d4b0863e53935705c6e2adefad18c1c4722a1d26ce72f5483d0b2f"
TIES = ((W, 1, 3321), (B, 1, 5166), (A, 1, 4511), (W, 1, 4300), (A, 1, 3142))
# Nonnegative sector tables lifting the five boundary rays (X,Y,Z).
LIFTS = {
    (0, 6, 14): (3, 0, 3, 0, 0, 2, 3, 3, 3),
    (0, 3, 8): (1, 0, 3, 1, 0, 2, 2, 0, 1),
    (24, 3, 24): (1, 10, 3, 11, 14, 8, 2, 0, 1),
    (18, 3, 18): (2, 8, 0, 7, 10, 4, 1, 3, 2),
    (6, 9, 22): (6, 4, 0, 1, 2, 0, 3, 9, 6),
}
dot = S["dot"]


def linear(coeffs, vectors):
    assert len(coeffs) == len(vectors)
    return tuple(dot(coeffs, v) for v in zip(*vectors, strict=True))


def diff(a, b):
    return linear((1, -1), (a, b))


def vector(seq):
    c = Counter(3 * i + j for i, j in pairwise(seq))
    return tuple(c[k] for k in range(9))


def intakes():
    result = {}
    for name, digest in [("returns", RAW), ("steps", STEPS)]:
        for rev, u, j, h, delay, start, *tail in S["load"](
            E / (name + ".json.gz"), digest
        ):
            n, entries = tail if name == "steps" else (0, tail[0])
            assert start == 2 * j - 1 + (u == h) + delay
            result[rev, u, j, h, delay, n] = dict(entries)
    assert len(result) == 960
    return result


def replies(entries, u, j, h, rev, links, delay=0):
    word = bytes.fromhex(entries[u])
    k = 2 * j - 1 + (u == h) + delay
    first = k
    while word[k] < 251:
        k += 1
    assert k - first in ((0, 1) if delay else (2,))
    ans = []
    while word[k] >= 251:
        ans.append(sorted(links[u], reverse=rev)[word[k] - 251])
        k += 1
    return ans


def check_paid_prefix(p, u, s, t, v, rev, links, entries):
    # At a tie every internal worker sees its untouched prefix. Only at the
    # receiver are the two issues grouped, then both credits in priority order.
    expected = defaultdict(list)
    for i, worker in enumerate(p[: v + 1]):
        if i:
            slots = sorted((w for w in links[worker] if w in links), reverse=rev)
            expected[worker].append(251 + slots.index(p[i - 1]))
        if i < v:
            expected[worker].append(248 + links[worker].index(p[i + 1]))
    assert p[s] == p[t] == p[v] == u
    left, x, right, y = expected[u][-4:]
    expected[u][-4:] = [left, right, *sorted((x, y))]
    for worker, row in expected.items():
        assert bytes.fromhex(entries[worker]).startswith(bytes(row))


def constraints(paths, links, book, trial):
    arms = {}
    extra = {False: [], True: []}
    for u, j in MENU:
        for h, p in paths.items():
            s, t, v = [i for i, w in enumerate(p) if i and w == u][j - 1 : j + 2]
            if not set(p[s + 1 : t]).isdisjoint(p[t + 1 : v]):
                continue
            seq = S["sectors"](p, book)
            a, b = seq[s : t + 1], seq[t : v + 1]
            x, y = vector(a), vector(b)
            ends = [p[t - 1], p[v - 1]]
            for rev in (False, True):
                entries = trial[rev, u, j, h, 0, 0]
                pay = replies(entries, u, j, h, rev, links)
                if len(pay) == 1:
                    sign = 1 if pay == [ends[1]] else -1
                    assert pay == [ends[int(sign == 1)]]
                else:
                    assert pay == sorted(ends, reverse=rev)
                    sign = 0
                    check_paid_prefix(p, u, s, t, v, rev, links, entries)
                    if (u, j, h) in (TIES[0], TIES[1], TIES[2], TIES[4]):
                        # Recompute costs from the actual paid endpoint sectors.
                        i, jj = (a[-1], b[-1]) if ends == pay else (b[-1], a[-1])
                        r = vector(a[:-1] + [i])
                        z = vector([a[0]] + b[1:-1] + [jj])
                        extra[rev].extend((diff(x, y), diff(r, x), diff(z, y)))
                assert arms.setdefault((u, j, h), (x, y, sign)) == (x, y, sign)
    assert [sum(k[:2] == m for k in arms) for m in MENU] == [17, 17, 41, 43]
    assert sum(not s for x, y, s in arms.values()) == 26
    assert all(S["eliminate"](a)[0] == 8 for a in extra.values())
    return arms


def proof(arms, trial, links):
    def d(k):
        return diff(*arms[k][:2])

    ties = [d(k) for k in TIES]
    assert all(arms[k][2] == 0 for k in TIES)
    assert {d(k) for k in arms if arms[k][2] == 0} == set(ties)
    assert S["eliminate"](ties)[0] == 5
    x, z, _ = arms[A, 1, 4947]
    y, zz, _ = arms[A, 1, 5172]
    assert zz == z and y == (0, 0, 1, 0, 0, 0, 0, 1, 0)
    assert x == (0, 1, 0, 0, 1, 0, 0, 0, 0)
    assert arms[A, 1, 3142][1] == z == (0, 0, 1, 1, 0, 1, 0, 1, 2)
    assert arms[A, 1, 4947][2] == -1
    xyz = (x, y, z)
    assert linear((-2, 0, 3), xyz) == linear(
        (0, -1, 0, 3, -3, 1), ties + [(0, 0, 8, 0, 0, 0, 0, 6, 0)]
    )
    k = (B, 1, 5397)
    assert arms[k][2] == -1
    assert linear((-1, -14, 6), xyz) == linear((-1, 1, -2, 4, -5, -3), ties + [d(k)])

    def test(p, closed=False):
        assert min(p) >= (0 if closed else 1)
        for a, b, sign in arms.values():
            gap = dot(p, diff(a, b))
            if sign == 0:
                assert gap == 0
            else:
                assert sign * gap >= (0 if closed else 1)
        return tuple(dot(p, t) for t in xyz)

    for target, p in LIFTS.items():
        assert test(p, True) == target
    assert min(map(sum, zip(*LIFTS.values()))) > 0
    test((1,) * 9)
    for p in ((2, 1, 0, 0, 2, 1, 1, 3, 2), (1, 2, 3, 3, 1, 2, 2, 0, 1)):
        assert test(p, True) in ((3, 3, 8), (3, 3, 10))
        assert all(dot(p, diff(a, b)) * s > 0 for a, b, s in arms.values() if s)
    # Twice the sharp prices. Both sides of 3/4 and the shortest examples.
    for first, last in [(4, 13), (5, 14), (7, 19), (7, 22)]:
        g = 2 * (last - 3 * first)
        v = first - g // 2
        p = (v, v + g, v + 2 * g, v + 2 * g, v, v + g, v + g, v - g, v)
        assert test(p) == (2 * first, 2 * first, 2 * last)
        assert all(
            (n - v - 2 * first * (k % 3 - k // 3)) % 6 == 0 for k, n in enumerate(p)
        )
    short = [
        (a, b)
        for a in range(18)
        for b in range(18)
        if 8 * a < 3 * b < 10 * a and a % 3 == b % 3 != 0 and a + b <= 17
    ]
    assert short == [(4, 13)]

    # One more grant or two at 4945. Check the joint intake at 5170.
    for h, delay, n in [
        (4947, 0, 2),
        (5172, 0, 2),
        (4726, 0, 1),
        (4726, 1, 2),
        (3142, 1, 1),
        (4513, 0, 1),
    ]:
        for rev in (False, True):
            entries = trial[rev, A, 1, h, delay, n]
            assert replies(entries, A, 1, h, rev, links, delay) == sorted(
                [4945, 4947], reverse=rev
            )
            if delay:
                assert all(248 <= b < 251 for b in bytes.fromhex(entries[A])[1:3])
    v = arms[A, 1, 4726][0]
    w = arms[A, 1, 4513][0]
    assert linear((3, 3, -4, -11), (v, z, x, y)) == linear((-1, -2, 1, 4, -5), ties)
    system = ties + [diff(x, y), linear((2, -1, -1), (v, x, z)), diff(v, w)]
    rank, det = S["eliminate"]([t[:8] for t in system])
    assert (rank, abs(det)) == (8, 18)
    assert all(sum(t) == 0 for t in system)
    r = arms[A, 4, 3142][0]
    assert linear((6, -9, 3), (r, z, x)) == linear(
        (1, 2, -1, -1, 8, 5, -3), ties + [diff(x, y), diff(v, w)]
    )

    # Kernel after the two undelayed top-up equalities. At the two endpoints
    # g / X = -1/4, 1/3 only weak signs and nonnegativity are needed.
    u = (1,) * 9
    c = (-1, -2, 3, 0, 2, 4, 1, -3, -1)
    assert S["eliminate"](ties + [diff(x, y), diff(v, w)])[0] == 7
    assert all(dot(t, c) == dot(t, u) == 0 for t in ties + [diff(x, y), diff(v, w)])
    assert [tuple(dot(t, b) for t in (x, v, z, r)) for b in (u, c)] == [
        (2, 4, 6, 8),
        (0, -2, 2, 3),
    ]
    assert test(linear((4, -1), (u, c)), True) == (8, 8, 22)
    assert test(linear((3, 1), (u, c)), True) == (6, 6, 20)
    assert all((1 + k - 2 * (i % 3 - i // 3)) % 3 == 0 for i, k in enumerate(c))

    # Control. A launch-dependent delay with the same four complete arm times.
    p = (3, 2, 7, 4, 6, 8, 5, 1, 3)
    assert test(p) == (8, 8, 26)
    assert all((t - 2 * (k % 3 - k // 3)) % 3 == 0 for k, t in enumerate(p))
    duration = {2: 8, 4: 14, 6: 26, 8: 35}
    handling = 1
    delays = {2: 8, 4: 6, 6: 12, 8: 9}
    for (u, j, h), (left, right, _) in arms.items():
        if u != A:
            continue
        n = sum(left)
        assert dot(c, left) == {2: 0, 4: -2, 6: 2, 8: 3}[n]
        assert sum(right) == 6 and dot(c, right) == 2
        assert dot(p, left) == duration[n] and dot(p, right) == 26
        for rev in (False, True):
            for delay in (0, 1):
                for extra in (0, 1, 2):
                    entries = trial[rev, A, j, h, delay, extra]
                    first = duration[n] - handling
                    lag = delays[n] * delay
                    second = lag + duration[6 - 2 * extra] - handling
                    pay = ([4947] if first <= second else []) + (
                        [4945] if second <= first else []
                    )
                    assert replies(entries, A, j, h, rev, links, delay) == sorted(
                        pay, reverse=rev
                    )
                    if delay:
                        if bytes.fromhex(entries[A])[2 * j] >= 251:
                            assert first + handling == lag
                        else:
                            assert first > lag


def check():
    _, links, _, book, paths, _ = run_path(str(HERE / "first_response.py"))["inputs"]()
    paths = {h: p for h, p in paths.items() if p.count(B) >= 6}
    assert len(paths) == 43
    trial = intakes()
    arms = constraints(paths, links, book, trial)
    common = {h for u, j, h in arms if u == A and j == 1}
    assert len(common) == 17 and common == {h for u, j, h in arms if u == A and j == 4}
    packets = S["load"](
        "relay_pair.json.gz", run_path(str(HERE / "relay_pair.py"))["DIGEST"]
    )
    for rev, panel in enumerate(packets):
        local = {
            h: (word, payload)
            for h, rows in panel
            if h in common
            for u, word, payload in rows
            if u == A
        }
        assert local.keys() == common and all(t == local[4947] for t in local.values())
        for h, extra in ((4726, 2), (3142, 1)):
            early = trial[rev, A, 1, h, 1, extra][A]
            assert early[:4] == local[h][0][:4]
            assert early[:6] == trial[rev, A, 1, 4726, 1, 2][A][:6]
    proof(arms, trial, links)
    print("118 comparisons, 26 ties, five boundary lifts, two rank-eight controls.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
