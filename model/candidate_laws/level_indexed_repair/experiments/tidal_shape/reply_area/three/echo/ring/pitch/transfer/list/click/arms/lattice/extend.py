"""Finite reduction for recentered grant thresholds and arbitrarily many paid blocks."""

from functools import cache
from pathlib import Path
from runpy import run_path
from itertools import combinations


L = run_path(str(Path(__file__).resolve().with_name("panel.py")))
P = L["P"]
IDS = P["IDS"][1:7]
doors = P["NEAR"][1:7]


@cache
def turn(s, pulse=()):
    # A full response in the two service lanes. Pulse after the recipient group.
    hand, st = list(s[:6]), list(s[6:])
    ret = [0, 0]
    for parity in (0, 1):
        st[3 - 3 * parity] += 1
        for i in range(parity, 6, 2):
            work = min(st[i], 3)
            st[i] -= work
            for _ in range(work):
                v = doors[i][hand[i]]
                hand[i] = (hand[i] + 1) % 3
                if v in IDS:
                    st[IDS.index(v)] += 1
                elif v in (19, 40):
                    ret[(19, 40).index(v)] += 1
        for v in pulse:
            if v % 2 != parity:
                st[IDS.index(v)] += 1
    return tuple(hand + st), tuple(ret)


@cache
def quiet(s, n):
    for _ in range(n):
        s = turn(s)[0]
    return s


@cache
def outcomes(s, pair):
    # Start 24 turns after the previous target. No grants through turn 52.
    assert quiet(s, 4) == s
    # A pulse may arrive independently on any turn from 53 through 82.
    panel = {(quiet(s, 28), pair)}
    for _ in range(30):
        nxt = set()
        for z, rem in panel:
            for j in range(len(rem) + 1):
                for g in combinations(rem, j):
                    y = turn(z, g)[0]
                    assert max(y[6:]) <= 4, y
                    nxt.add((y, tuple(v for v in rem if v not in g)))
        panel = nxt
    after = frozenset(quiet(z, 6) for z, rem in panel if not rem)
    assert all(quiet(y, 4) == y for y in after)
    return after


def periods(s):
    assert quiet(s, 4) == s
    bits = []
    for _ in range(4):
        s, ret = turn(s)
        bits.append(ret)
    return sum(
        (L["C"]["period"](v) == 2) << i for i, v in enumerate(zip(*bits, strict=True))
    )


# In units of 1/40, the influence of prior extra issues on receipt counts.
K = (14, 21, 9, 6, 9, 21)


def drift():
    for i, w in enumerate(K):
        assert 3 * w - K[i - 1] - K[(i + 1) % 6] == 40 * (i in (1, 5))
        assert 40 * (i in (0, 3)) + K[i] + K[(i + 3) % 6] == (60 if i in (0, 3) else 30)
    assert sum(K) == 80 and max(K) == 21
    # Four units at most after service in the pulse band. At a coupled site
    # the door-rounding errors contribute at most 4 after applying I+K/40.
    assert -9 * 40 + 6 * 21 + 4 * 40 < -40
    assert 27 * 20 - 4 * 80 - 4 * 40 > 0


def recentered(word):
    """Receipt thresholds for extending the three-step protocol, planned before release."""
    due = {v: [] for v in P["IDS"]}
    grants = [0] * 6
    for j, pair in enumerate(L["pairs"](word), 1):
        for v in pair:
            i = IDS.index(v)
            shift = sum(K[(i - r) % 6] * n for r, n in enumerate(grants)) // 40
            due[v].append(64 * j if v in (8, 23) else 48 * j + shift)
        for v in pair:
            grants[IDS.index(v)] += 1
    return due


def prove():
    drift()
    seen = set()
    pending = {
        (k, quiet(P["FIRST"][1:7] + tuple(plan.count(v) for v in IDS), 24))
        for k, plan in enumerate(L["OPEN"])
    }
    while pending:
        k, s = pending.pop()
        seen.add((k, s))
        assert periods(s) == k
        for command, (a, b) in enumerate(L["TOGGLE"]):
            for y in outcomes(s, a):
                for z in outcomes(y, b):
                    t = (k ^ command, z)
                    if t not in seen:
                        pending.add(t)
    assert len(seen) == 16
    print(
        "16 recurrent boundary states closed under every command and allowed trigger order."
    )


if __name__ == "__main__":
    prove()
