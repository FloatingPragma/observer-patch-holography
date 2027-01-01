"""Check the sharp clock and delay bounds on matched 131 and 170 payments."""

from collections import Counter, defaultdict, deque
from gzip import decompress
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
TRIALS = run_path(str(HERE.parents[1] / "relay/trials.py"))["trials"]
SIX = {"A/0-31", "A/12-31", "C/0-31", "C/12-31", "C/12-50", "C/14-50"}
LEFT = "A/0-12-27-44-71"
RIGHT = "B/14-31-46-50-71"


def select(key, words, row):
    """Keep actual pulses, even if they precede the end of an intake."""
    pulses = {
        u: [i for i, e in enumerate(words[u]) if e == (1, v)]
        for u, v in ((131, 170), (170, 135))
    }
    chosen = {u: set(p) for u, p in pulses.items()}
    edges = []
    for u, v in ((131, 170), (170, 131)):
        assert row["start"][str(u)][2] == 1
        send = [i for i, e in enumerate(words[u]) if e == (0, v)]
        hear = [i for i, e in enumerate(words[v]) if e == (1, u)]
        for i, k in zip(send, hear, strict=True):
            j = i - 1
            while j >= 0 and not words[u][j][0]:
                j -= 1
            assert j >= 0 and i - j <= 3
            while k + 1 < len(words[v]) and words[v][k + 1][0]:
                k += 1
            edges.append((u, j, v, k))
            chosen[u].add(j)
            chosen[v].add(k)
    a, b = pulses[131], pulses[170]
    arrows = {(i, j) for u, i, v, j in edges if u == 170}
    first = all((b[i - 1], a[j - 1]) in arrows for i, j in [(4, 3), (8, 6), (17, 14)])

    def stamps(u, indices):
        return tuple(
            row["start"][str(u)][0] + sum(f for f, _ in words[u][: i + 1])
            for i in indices
        )

    if key in SIX:
        if first:
            assert stamps(170, [b[3], b[7], b[16]]) == (25, 34, 58)
            assert stamps(131, [a[2], a[5], a[13]]) == (35, 46, 73)
        else:
            assert any(i > b[3] and j == a[2] for i, j in arrows)
        assert len(a) == 14 and len(b) == 17
        assert first == key.endswith("-31")
    if key == LEFT:
        assert stamps(170, [b[14], b[18]]) == (52, 64)
        assert stamps(131, [a[11], a[15]]) == (67, 79)
        assert (b[14], a[11]) in arrows and (b[18], a[15]) in arrows
    if key == RIGHT:
        (last,) = [i for i, j in arrows if j == a[10]]
        assert stamps(170, [b[2], b[13], last]) == (22, 49, 50)
        assert stamps(131, [a[1], a[10]]) == (32, 62)
        assert (b[2], a[1]) in arrows
        assert any(i > b[13] and j == a[10] for i, j in arrows)
    rank = {u: {i: j for j, i in enumerate(sorted(t))} for u, t in chosen.items()}
    layout = [(u, len(rank[u]), [rank[u][i] for i in p]) for u, p in pulses.items()]
    links = sorted((u, rank[u][i], v, rank[v][j]) for u, i, v, j in edges)
    tag = json.dumps([layout, links], separators=(",", ":"))
    return rank, layout, links, tag, first


def order(w, pr, sink):
    """Carry the latest selected position of each reader through every payment."""
    u0, u1 = 131, 170
    nxt = {u: 0 for u in w}
    stamp = {u: (-1, -1) for u in w}
    waits = defaultdict(deque)
    out = set()
    todo = deque(w)
    while todo:
        u = todo.popleft()
        i = nxt[u]
        a, b = stamp[u]
        while i < len(w[u]):
            pay, v = w[u][i]
            if pay:
                q = waits[v, u]
                if not q:
                    break
                x, y = q.popleft()
                a = max(a, x)
                b = max(b, y)
                if u == u0 and i in pr[u]:
                    if b >= 0:
                        out.add((u1, b, u, pr[u][i]))
                    a = pr[u][i]
                if u == u1 and i in pr[u]:
                    if a >= 0:
                        out.add((u0, a, u, pr[u][i]))
                    b = pr[u][i]
            elif v != sink:
                q = waits[u, v]
                if not q:
                    todo.append(v)
                q.append((a, b))
            i += 1
        stamp[u] = (a, b)
        nxt[u] = i
    assert all(nxt[u] == len(w[u]) for u in w)
    assert not any(waits.values())
    return out


def verify(layout, links, constraints, bundle, kind):
    assert len(bundle) == 3
    for scenario, dates in enumerate(bundle):
        assert all(type(x) is int for x in dates)
        p, q, offset, *t = dates
        assert p > 0 and q > 0
        if kind == "six":
            assert 13 * q == 11 * p
            num, den = 5, 13
        else:
            assert 15 * q == 13 * p
            num, den = (7, 13) if kind == "strict" else (8, 15)
        nonstrict = kind == "limit"
        gap = 0 if nonstrict else 1
        assert len(t) == sum(n for u, n, seq in layout)
        times = {}
        for s, (u, n, seq) in enumerate(layout):
            values = t[:n]
            t = t[n:]
            times[u] = values
            assert all(y >= x + gap for x, y in zip(values, values[1:]))
            period, origin = (p, 0) if s == 0 else (q, offset)
            for k, index in enumerate(seq):
                deviation = abs(values[index] - origin - k * period)
                assert 2 * den * deviation <= (num * p if scenario == s else 0)
        assert all(times[v][j] >= times[u][i] + gap for u, i, v, j in constraints)
        delays = defaultdict(list)
        for u, i, v, j in links:
            delays[u].append(times[v][j] - times[u][i])
        for lane in delays.values():
            assert min(lane) >= gap
            assert den * (max(lane) - min(lane)) <= (num * p if scenario == 2 else 0)


def check(full):
    dates = json.loads(decompress((HERE / "dates.json.gz").read_bytes()))
    seen = defaultdict(set)
    for n, turn, total in [
        (2, False, 198),
        (3, False, 660),
        (4, False, 1485),
        (5, False, 321),
        (5, True, 321),
    ]:
        keys = set()
        close = Counter()
        for key, w, r, _ in TRIALS(n, turn):
            if not full and key not in SIX:
                continue
            assert key not in keys
            keys.add(key)
            rank, layout, links, tag, first = select(key, w, r)
            close[first] += 1
            constraints = order(w, rank, r["sink"])
            if key in SIX:
                verify(layout, links, constraints, dates["six"][tag], "six")
                seen["six"].add(tag)
            if full:
                limited = tag in dates["strict"]
                verify(
                    layout,
                    links,
                    constraints,
                    dates["main"][tag],
                    "limit" if limited else "main",
                )
                seen["main"].add(tag)
                if limited:
                    verify(layout, links, constraints, dates["strict"][tag], "strict")
                    seen["strict"].add(tag)
            if not full and keys == SIX:
                break
        print(
            n,
            turn,
            len(keys),
            "books,",
            close[True],
            "with all three matches",
            flush=True,
        )
        if not full:
            assert keys == SIX
            break
        assert close[True] == {2: 135, 3: 360, 4: 630, 5: 63}[n]
        assert len(keys) == total
        if n == 5:
            assert {LEFT, RIGHT} <= keys
    for k in ("six", "main", "strict") if full else ("six",):
        assert seen[k] == dates[k].keys()
        print(k, len(seen[k]), "layouts checked")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--all"]):
        raise SystemExit("Use python3 -IBS check.py [--all] with assertions enabled.")
    check(bool(sys.argv[1:]))
