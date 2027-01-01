"""First returns and order counts from the continuous nine-issue rounds."""

from collections import Counter, defaultdict
import gzip
import json
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "rounds.py"))
A, L, S, T, P = (R[k] for k in ("A", "L", "S", "OPTIONS", "P"))
X, Y, Z = R["X"], R["Y"], (1, 0, 1, 0)
FIRST = {(X, (33, 3)): 1, (X, (7, 3)): -1, (Y, (33, 0)): -1, (Y, (7, 0)): 1}
SECOND = {(X, (33, 0)): 1, (X, (7, 0)): -1, (Z, (33, 3)): -1, (Z, (7, 3)): 1}


def signed(home, word):
    # One symbol per issue, retaining the preceding receipt if there was one.
    sender = None
    events = []
    for tag in bytes.fromhex(word):
        code = tag % 8
        if code >= 3:
            assert sender is None
            sender = P["incoming"][str(home)][code - 3]
        else:
            events.append((sender, L[code] if home == 0 else code))
            sender = None
    assert sender is None
    return tuple(events)


def read():
    raw = gzip.decompress(R["OUT"].read_bytes())
    assert sha256(raw).hexdigest() == R["DIGEST"]
    rows, paths = R["inspect"](raw)
    symbols = {
        k: {h: signed(h, w) for h, w in zip(A, row, strict=True)}
        for k, row in rows.items()
    }
    missed = R["missing"](rows, (33, 7))
    prep = {s: R["segment"](b)[0][0] for s, b in zip(S, json.loads(raw), strict=True)}
    assert len(set(prep.values())) == 53
    for n, unresolved in ((4, 3), (5, 0)):
        groups = defaultdict(set)
        for (s, t), entry in symbols.items():
            groups[prep[s], entry[0][:n]].add(missed[s, t])
        assert sum(len(g) > 1 for g in groups.values()) == unresolved
    for (s, t), entry in symbols.items():
        c = t[0]
        m = entry[0]
        p = next(i for i, (_, u) in enumerate(m) if u == c)
        stops = sum(m[i][1] != m[i + 1][0] for i in range(p))
        d = 1 + (P["doors"][str(c)].index(0) - s[A.index(c)]) % 3
        assert missed[s, t] == (c == 65 or stops == 2 or (stops == 1 and d == 3))

    for d in FIRST, SECOND:
        counts = Counter()
        for key, z in d.items():
            c = key[1][0]
            for path in paths[key]:
                counts[c, path] += z
        assert not any(counts.values())
        assert sum(z * missed[key] for key, z in d.items()) == -1
        assert all(sum(d.get((s, t), 0) for t in T) == 0 for s in S)
    for c in (33, 7):
        a = paths[X, (c, 0)]
        assert paths[Z, (c, 3)] == a[1:] + a[:1]
    for t in T:
        for s in X, Z:
            assert tuple(u for u, _ in symbols[s, t][0] if u) == (t[0], 65, 33, 7)
    return symbols, rows


def readouts(first, second):
    w = first[0] + second[0]
    senders = tuple(u for u, _ in w if u)
    assert len(senders) == 8
    for i in range(4):
        for k in range(1, 4):
            yield ("receipts", k), senders[i : i + k]
    for i, (u, v) in enumerate(w[:9]):
        for k in range(1, 10):
            yield ("issues", k), w[i : i + k]
        if u == 33 and v == 7 and w[i + 8][0] is None:
            yield "eight", 1
        # First later receipt at 0 from this payee, with its response at 0.
        j = next(j for j in range(i + 1, 18) if w[j][0] == v)
        leaf = first[v] + second[v]
        h = [h for h, (source, _) in enumerate(leaf) if source == 0][i // 3]
        r = next(r for r in range(h, len(leaf)) if P["doors"][str(v)][leaf[r][1]] == 0)
        assert sum(source == 0 for source, _ in leaf[: r + 1]) == sum(
            dest == v for _, dest in w[:j]
        )
        assert sum(P["doors"][str(v)][d] == 0 for _, d in leaf[: r + 1]) == sum(
            source == v for source, _ in w[: j + 1]
        )
        event = (v, w[i + 1 : j + 1], leaf[h : r + 1])
        yield "return", event
        yield "with sender", (u, event)
        if u == v:
            dates = sum(source is not None for source, _ in w[i + 1 : j + 1])
            yield "launch", (u, j - i - 1, dates)


def changes(records):
    # Pooled occurrences per round. Coefficients for t, u multiplied by 6;
    # t^2, u^2, tu divided by 54. Reference multiplied by 1944.
    tables = defaultdict(lambda: [Counter() for _ in range(6)])
    for s, a, b in product(S, T, T):
        x, y = (FIRST.get((s, c), 0) for c in (a, b))
        h, k = (SECOND.get((s, c), 0) for c in (a, b))
        weights = (1, x + y, h + k, x * y, h * k, x * k + h * y)
        for key, event in readouts(records[s, a], records[s, b]):
            for counter, z in zip(tables[key], weights, strict=True):
                if z:
                    counter[event] += z
    return tables


def reverse_questions(rows):
    """Use the peer reader for both endpoints and compare 0's local answer."""
    trips = run_path(str(HERE / "reverse_clock.py"))["trips"]
    raw = defaultdict(lambda: [Counter() for _ in range(6)])
    for s, a, b in product(S, T, T):
        x, y = (FIRST.get((s, c), 0) for c in (a, b))
        h, k = (SECOND.get((s, c), 0) for c in (a, b))
        pair = rows[s, a], rows[s, b]
        hub = signed(0, pair[0][0]) + signed(0, pair[1][0])
        for v in L:
            back = trips(pair, v, 0)
            assert all(d == 1 for d, w, p, q in back)
            i = next(j for j, (src, _) in enumerate(hub[:9]) if src == v)
            j = next(j for j in range(i, len(hub)) if hub[j][1] == v)
            wait = sum(src is not None for src, _ in hub[i + 1 : j + 1])
            assert wait == back[0][1]
            if s == X:
                assert (wait == 2) == (v == 33 and a[0] != 33 and b[1] == 3)
                if v == 7:
                    assert wait == int(a[0] != 7)
            if s == Z and v == 33:
                assert wait == 1
            if s == Z and v == 7 and a[1] == 3:
                assert wait == int(a[0] != 7 and b[1] == 3)
            if s == Y and a[1] == 0:
                assert wait == {33: 2, 7: 1, 65: 0}[v]
            for column, z in enumerate((1, x + y, h + k, x * y, h * k, x * k + h * y)):
                if z:
                    raw[v, "first"][column][wait] += z
                    for event in back:
                        raw[v, "all"][column][event] += z
    for v in L:
        assert all(not any(m.values()) for m in raw[v, "all"][1:])
        base, dt, du, *second = raw[v, "first"]
        assert base == Counter({0: 798, 1: 852, 2: 294})
        assert all(not any(m.values()) for m in second)
        assert (
            dt
            == {
                7: Counter({0: -6, 1: 6}),
                33: Counter({0: 6, 1: -3, 2: -3}),
                65: Counter(),
            }[v]
        )
        assert (
            du
            == {
                7: Counter({0: -3, 1: 3}),
                33: Counter({0: 0, 1: 3, 2: -3}),
                65: Counter(),
            }[v]
        )
    print(
        "First 7 report P(wait=1) changes by t+u/2. First 33 report P(wait=2) changes by -(t+u)/2."
    )


def check():
    records, rows = read()
    reverse_questions(rows)
    tables = changes(records)
    assert all(
        not any(x.values())
        for key, tab in tables.items()
        if key != ("issues", 9)
        for x in tab[3:]
    )
    assert len(tables["return"][0]) == 366 and len(tables["with sender"][0]) == 564
    assert all(not any(x.values()) for x in tables["return"][1:])
    assert not any(tables["with sender"][2].values())
    assert tables["launch"][1] == Counter(
        {(33, 6, 2): 3, (33, 5, 2): -1, (33, 6, 3): -2}
    )
    assert not any(tables["launch"][2].values())
    assert all(not any(x.values()) for k in (1, 2) for x in tables["receipts", k][1:])
    triple = tables["receipts", 3]
    assert triple[0][33, 65, 33] == 213 and tables["eight"][0][1] == 1188
    assert sum(n for (u, i, c), n in tables["launch"][0].items() if u == 33) == 216
    assert triple[1][33, 65, 33] == 2
    assert not any(triple[2].values())
    assert tables["eight"][1][1] == 0 and tables["eight"][2][1] == -3
    assert all(not any(v.values()) for v in tables["issues", 9][3:5])
    for arm, depth in ((1, 7), (2, 9)):
        assert (
            next(k for k in range(1, 10) if any(tables["issues", k][arm].values()))
            == depth
        )
    print(
        "Base counts per 1944 rounds:",
        triple[0][33, 65, 33],
        tables["eight"][0][1],
        sum(n for (u, i, c), n in tables["launch"][0].items() if u == 33),
    )
    print("ΔU=t/3, ΔV=-u/2. Full return segments and duration contrasts checked.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions")
    check()
