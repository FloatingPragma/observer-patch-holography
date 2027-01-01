"""Construct three prediction tables by finite local counting, with no trial books."""

from collections import defaultdict
from functools import cache
from itertools import product
from pathlib import Path
from runpy import run_path

root = Path(__file__).resolve().parent.parent
check = run_path(str(root / "check.py"))
ev = run_path(str(root.parent / "stationary.py"))
ports = ev["PORTS"]
step = ev["step"]
parent = run_path(str(root.parent / "check.py"))
row = parent["setup"](False)
_, offsets = ev["READ"]["normalize"](row)
h = tuple((29 * j) % 40 for j in (0, 1, 4, 11, 29, 36, 39, 0))
a = (0, 0, 1, 3, 0, -3, -1, 0)


@cache
def cls(s):
    return (2, 0, 1, 5, 7, 6, 4, 3).index(check["account"](s, a, 8, ports))


@cache
def phase(s):
    return (check["account"](s, h, 40, ports) + 30 - check["HIT"][cls(s)]) % 40


@cache
def obs(s):
    return (s[0],) + tuple(
        int(any(ports[i][(s[i - 1] + j) % 3] == 1 for j in range(s[k])))
        for i, k in [(2, 6), (6, 8)]
    )


def nxt(s, g):
    return step(s, g)[0]


def graph(starts):
    states = set(starts)
    while True:
        n = {nxt(s, g) for s in states for g in (0, 1)}
        if n <= states:
            return states
        states.update(n)


starts = [
    tuple((c - d) % 3 for c, d in zip(hand[1:], offsets[1:])) + (0,) * 3
    for hand in ev["PANEL"]["openings"](row, ev["READ"])
]

periods = {1: 54, 2: 21, 6: 21, 3: 9, 5: 9, 4: 6}
listeners = ((2, 5, 15), (5, 2, 9))


def decoder():
    """What 8 can infer at the end of forty quiet intakes."""
    states = graph([s + (0, 0, 0) for s in product(range(3), repeat=6)])
    assert len(states) == 2037
    short = defaultdict(set)
    code = {}
    ends = {}
    for s in sorted(states):
        for grant in (0, 1):
            z = nxt(s, grant)
            assert cls(z) == cls(s) and phase(z) == (phase(s) + 29 + grant) % 40
        history = []
        for _ in range(40):
            history.append(obs(s))
            s = nxt(s, 0)
        short[tuple(history[:39])].add((cls(s), (phase(s) - 29) % 40))
        key = tuple(x[1:] for x in history)
        assert code.setdefault(key, (cls(s), phase(s))) == (cls(s), phase(s))
        assert ends.setdefault(key, s) == s
    assert len(code) == 894 and any(
        len(set(x[1] for x in v)) > 1 for v in short.values()
    )
    return code


def tours(s, pr=False):
    """Propagate receipt counts by maxima. 19 can only relay old reports back to 8."""
    word = [[] for _ in range(7)]
    known = [[0] * 7 for _ in range(7)]
    for t in range(280):
        ph = phase(s)
        h = list(s[:6])
        stock = [0, 1, s[6], 0, s[7], 0, s[8]]
        for lane in ((2, 4, 6), (1, 3, 5)):
            inbox = defaultdict(list)
            if 2 in lane:
                inbox[1].append(0)
            for u in lane:
                for _ in range(stock[u]):
                    v = ports[u][h[u - 1]]
                    h[u - 1] = (h[u - 1] + 1) % 3
                    if v > 0:
                        inbox[v].append(u)
                stock[u] = 0
            for v, lst in inbox.items():
                for u in sorted(
                    lst,
                    key=lambda u: row["incoming"][v].index(row["sites"][u]),
                    reverse=pr,
                ):
                    known[v] = list(map(max, known[u], known[v]))
                    known[v][v] += 1
                    word[v].append((u, ph, t, tuple(known[v])))
                stock[v] += len(lst) - (v == 1)
        s = nxt(s, 0)
    return word


def key(entries, mod=3):
    top = entries[-1][1]
    return tuple((v, (top - mark) % mod) for v, mark in entries)


def tables(pr, coverage=False):
    """Predict a pulse or its absence before the next mark at each reader."""
    central = {}
    near = {2: {}, 5: {}}
    no_marks = {2: defaultdict(set), 5: defaultdict(set)}
    for group, start in enumerate(starts):
        assert cls(start) == group
        c = tours(start, pr)
        for v, n in periods.items():

            def cycle(a):
                return [(u, p, t - a) for u, p, t, _ in c[v] if a <= t < a + 40]

            assert len(cycle(140)) == n and cycle(140) == cycle(180) == cycle(220)
        table = {2: {}, 5: {}}
        for j, (u, p, t, cr) in enumerate(c[2]):
            if not 180 <= t < 220 or u != 1 or cr[5] == c[2][j - 1][3][5]:
                continue
            ell = j + 1
            k = cr[5]
            i = c[5][k - 1][3][2]
            r = next(m + 1 for m, b in enumerate(c[5]) if b[3][2] >= ell)
            pulse = (p, ell - i, r - k)
            if coverage:
                pulse += (c[5][r - 1][3][2] - ell,)
            assert (group, p) not in central
            central[group, p] = pulse
            for v, num in [(2, ell), (5, k)]:
                index = (num - 1) % periods[v]
                assert index not in table[v]
                table[v][index] = pulse
        assert len(table[2]) == (2 if group in (0, 7) else 3)
        for v, peer, w in listeners:
            logs = [(u, b[peer]) for u, _, _, b in c[v]]
            n = periods[v]
            for j, (_, _, t, _) in enumerate(c[v]):
                if 180 <= t < 220:
                    before = logs[j - w : j]
                    answer = table[v].get(j % n)
                    assert (
                        key(before)
                        == key(logs[j - w - n : j - n])
                        == key(logs[j - w + n : j + n])
                    )
                    assert key(before) not in near[v]
                    near[v][key(before)] = answer
                    no_marks[v][key(logs[j - n : j], 1)].add(answer)
    assert {k: len(v) for k, v in near.items()} == {2: 168, 5: 72}
    for v in no_marks:
        assert any(len(group) > 1 for group in no_marks[v].values())
    assert sorted(x[:3] for (k, p), x in central.items() if k == 0) == [
        (1, 4, 2),
        (2, 4, 3),
    ]
    return central, near
