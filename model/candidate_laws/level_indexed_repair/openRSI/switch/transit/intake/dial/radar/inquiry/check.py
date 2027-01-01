"""Reconstruct the local replies and the strict timing constraints on one history."""

from collections import Counter, defaultdict, deque
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent

SHA = "4818029cdca192e0b3d342387b07ecb0ae5fcbcf0480c0de491aa1e83f840d7a"


def read():
    raw = decompress((HERE / "questions.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == SHA
    d = json.loads(raw)
    assert len(d["cases"]) == 120
    return d


def decode(d, k):
    row = d["cases"][k]
    orders = {}
    for name, z in row["words"].items():
        out, inc, _ = d["roster"][name]
        if name == "131" and k.startswith("flip-"):
            inc = inc[::-1]
        lookup = [(0, u) for u in out] + [(1, u) for u in inc]
        orders[int(name)] = tuple(lookup[n] for n in bytes.fromhex(z))
    return orders


def incoming(w, u):
    return [v for i, v in w[u] if i]


def first(d, k, w, v, c):
    """First direct reply whose sender has heard the specified 131 credit."""
    src = incoming(w, 131)
    m = d["cases"][k]["marks"][str(v)]
    origin = d["roster"][str(v)][2]
    for j, (u, mark) in enumerate(zip(src, m["131"], strict=True), 24):
        if u == v and j > c and mark > origin and m[str(v)][mark - origin - 1] >= c:
            return j, mark, m[str(v)][mark - origin - 1]
    return None


def index(w, u, v, n):
    return [j for j, evt in enumerate(w[u]) if evt == (1, v)][n - 1]


def intake(word, j):
    assert word[j][0]
    a, b = j, j + 1
    while a > 0 and word[a - 1][0]:
        a -= 1
    while b < len(word) and word[b][0]:
        b += 1
    return tuple(v for _, v in word[a:b])


def compare(w, sink):
    # received outside and local counts in the same forward walk
    ready = deque(w)
    q = defaultdict(deque)
    state = {u: (0, 0, 0) for u in w}
    pos = dict.fromkeys(w, 0)
    events = []
    while ready:
        u = ready.popleft()
        i = pos[u]
        x, y, z = state[u]
        while i < len(w[u]):
            inc, v = w[u][i]
            if inc:
                if not q[v, u]:
                    break
                a, b, c = q[v, u].popleft()
                x, y, z = max(a, x), max(b, y), max(c, z)
                if u == 131 and v == 170:
                    x += 1
                if u == 170 and v == 135:
                    y += 1
            if u == 135:
                z += 1
            if u == 135 or inc and ((u, v) == (131, 170) or (u, v) == (170, 135)):
                events.append((u, x, y, z))
            if not inc and v != sink:
                if not q[u, v]:
                    ready.append(v)
                q[u, v].append((x, y, z))
            i += 1
        state[u] = x, y, z
        pos[u] = i
    assert all(pos[u] == len(w[u]) for u in w)
    return events


def three(events, word, c, o, k, rule="uniform", weak=False):
    """Dates in half units. On the alternate rule the two omitted increments
    are identified only from the signed history already available at 135."""
    drop = (
        rule != "uniform"
        and word[1] == (0, 170)
        and (rule == "original" or word[193:194] == ((0, 170),))
    )
    prices = [
        c * (i - int(drop) * (int(i >= 195) + int(i >= 196)))
        for i in range(len(word) + 1)
    ]
    a, b, t = [None], [None], [None]
    j = 0
    for u, x, y, z in events:
        if u == 135:
            issue = word[z - 1] == (0, 170)
            j += issue
            v = 2 * (prices[z] + 40 * j + (-1 if issue else k)) + int(
                drop and z == 196 and not issue
            )
        elif u == 131:
            v = 2 * (o + 46 * (x - 1) + prices[z])
        else:
            v = 2 * (40 * y + prices[z])
        for seq, i, h in ((a, x, 131), (b, y, 170), (t, z, 135)):
            prev = seq[i - (u == h)]
            if prev is not None:
                assert prev <= v if weak else prev < v, (u, x, y, z, h, prev, v)
        {131: a, 170: b, 135: t}[u].append(v)
    return a, b, t


# Two equal-prefix lower comparisons. Each tuple holds i,j for B_j before A_i.
LIMITS = {
    "count-6": ((17, 21), (32, 38), 17, 15, 7),
    "count-7": ((17, 21), (31, 37), 8, 7, 4),
    "count-12": ((10, 13), (33, 40), 27, 23, 26),
    "count-15": ((10, 13), (32, 39), 13, 11, 14),
    "station-135": ((5, 7), (31, 39), 16, 13, 30),
    "station-174": ((17, 21), (31, 37), 8, 7, 4),
    "station-50": ((10, 13), (37, 44), 31, 27, 18),
}


def pulses(e):
    return (
        [(y, n) for u, x, y, n in e if u == 131],
        [(x, n) for u, x, y, n in e if u == 170],
    )


def bound(key, events):
    """Use just the pulse order on one history. All witnesses are integers."""
    a, b = pulses(events)
    assert a[27][1] == 194 and b[32][1] == 196 and b[32][0] >= 28
    if key in LIMITS:
        left, right, p, q, g = LIMITS[key]
        assert left[0] < 28 < right[0] and g > 0
        for i, j in (left, right):
            assert a[i - 1][0] >= j and a[i - 1][1] == b[j - 1][1]
            assert (28 - i) * p + (j - 33) * q == g
    else:
        n = int(key.split("-")[1])
        assert 1 <= n <= 5
        p, q = (1, 1) if n < 3 else (15, 14)
        g = 0
    lo = max(
        y * q - (i - 1) * p for i, (y, n) in enumerate(a, 1) if y and b[y - 1][1] == n
    )

    def verify(o, c, weak):
        # o and c are in 1/200 units. Extend the two pulse trains in all
        # linearizations by checking their latest strict cross predecessors.
        def f(n):
            return 200 * 1000 * q * (n - int(n >= 195) - int(n >= 196)) + c * int(
                n >= 196
            )

        aa = [o + 200 * i * p + f(n) for i, (_, n) in enumerate(a)]
        bb = [200 * (j + 1) * q + f(n) for j, (_, n) in enumerate(b)]
        gaps = [v - u for seq in (aa, bb) for u, v in zip(seq, seq[1:])]
        for train, other, parents in ((aa, bb, a), (bb, aa, b)):
            gaps.extend(
                t - other[j - 1] for t, (j, n) in zip(train, parents, strict=True) if j
            )
        assert min(gaps) >= int(not weak), (key, lo, min(gaps))

    if g:
        assert 27 * p + lo == 33 * q + g
        verify(200 * lo, 200 * g, True)
        verify(200 * lo + q, 200 * g + 2 * q, False)
    else:
        verify(100 * (lo + 33 * q - 27 * p), 0, False)
    if key in ("count-12", "count-15"):
        assert a[30][0] >= 37 and a[30][1] == b[36][1] == 220


def credit(w, n):
    end = index(w, 131, 170, n)
    return 23 + sum(i for i, _ in w[131][: end + 1])


def covers(d, key, w, c):
    return [first(d, key, w, v, c) for v in (96, 168, 170)]


def pairs(d):
    for name in ("quiet", "early", "late"):
        keys = [f"{name}-{v}" for v in (27, 31)]
        m, r = [d["cases"][k] for k in keys]
        u, v = [decode(d, k) for k in keys]
        common = 195 if name == "quiet" else 199
        assert u[131][:common] == v[131][:common]
        count = 98 if name == "quiet" else 99
        assert m["marks"]["170"]["131"][:count] == r["marks"]["170"]["131"][:count]
        if name == "early":
            assert u[135] == v[135]
            trains = [pulses(compare(w, d["sink"])) for w in (u, v)]
            assert tuple(map(len, trains[0])) == (33, 39)
            assert [[n for _, n in train] for train in trains[0]] == [
                [n for _, n in train] for train in trains[1]
            ]
        for n, (k, w) in enumerate(zip(keys, (u, v), strict=True)):
            h = w[131]
            row = d["cases"][k]
            assert [credit(w, i) for i in (27, 28, 29)] == [
                117,
                121,
                124 if name == "quiet" else 123 + n,
            ]
            assert index(w, 131, 170, 28) == 194
            a, b = pulses(compare(w, d["sink"]))
            assert a[27][1] == (194 if name == "early" else 194 + 2 * n)
            if name == "quiet":
                i = [j for j, (p, _) in enumerate(h) if p][107 - 24]
                assert h[i + 1][0]
                assert covers(d, k, w, 121) == [
                    (122, 179, 121),
                    (123, 89, 122),
                    (124, 103, 123),
                ]
                continue
            assert h[199:202] == (
                ((1, 168), (1, 170), (0, 96)) if n else ((1, 170), (0, 96), (1, 168))
            )
            assert w[135][1] == (0, 170) and w[135][228:230] == ((1, 100), (0, 170))
            assert a[19] == (25, 146) and b[24][1] == 146
            assert a[32][1] == 228 and b[38] == (33, 230)
            if name == "early":
                assert row["trigger"] == [117, 186]
                assert covers(d, k, w, 117) == [
                    (119, 176, 117),
                    (118, 84, 117),
                    (121, 100, 119),
                ]
            else:
                assert (
                    row["words"] == d["cases"][k.replace("late", "one")]["words"]
                    and row["marks"]["170"]
                    == d["cases"][k.replace("late", "one")]["marks"]["170"]
                )
                assert row["trigger"] == [121, 195]
                assert covers(d, k, w, 121) == [
                    (122, 179, 121),
                    (124 - n, 89, 121),
                    (123 + n, 103, 122),
                ]
                assert h[195:199] == ((0, 96), (0, 168), (1, 96), (0, 170))
                peer = w[170]
                assert peer[172:174] == ((1, 131), (0, 131))
                assert h[:199].count((0, 170)) == peer[:173].count((1, 131))
                assert peer[:174].count((0, 131)) == 29
                assert 16 + sum(i for i, _ in peer[:173]) == 103


def predict(d, key, w, a, stats):
    row = d["cases"][key]
    c, j = row["trigger"]
    h = w[131]
    assert index(w, 131, 170, 28) < j and h[j - 1][0] and not h[j][0]
    assert 23 + sum(i for i, _ in h[:j]) == c
    mark = row["marks"]["170"]["131"][credit(w, 28) - 24]
    z, sent, seen = first(d, key, w, 170, c)
    i = [i for i, (p, _) in enumerate(h) if p][z - 24]
    block = intake(h, i)
    n = a[27][1]
    hit = (168 in block and mark == 101) == (n >= 196)
    if key.startswith("two-"):
        stats[n, hit] += 1
        return
    flip = key.startswith("flip-")
    who = int(key.split("-")[-1])
    joined = who in (31, 50, 71)
    assert hit and (n == 196) == (who in (31, 50))
    assert (z, sent, seen) == (123 + int(joined and not flip), 103, 122)
    assert block == (((170, 168) if flip else (168, 170)) if joined else (170,))
    if flip:
        other = decode(d, key[5:])
        assert {u: r for u, r in w.items() if u != 131} == {
            u: r for u, r in other.items() if u != 131
        }
    else:
        assert (z == 123 + int(n == 196)) == (who != 71)


def reports(w):
    """Each prefix through the first 99 receipts at 131. Counts from the cut."""
    issues = defaultdict(list)
    for u, book in w.items():
        for i, (p, v) in enumerate(book, 1):
            if not p:
                issues[u, v].append(i)
    reached = defaultdict(int)
    got = Counter()
    history = {u: bytearray(99) for u in w}
    credits = Counter()
    end = [i for i, (p, _) in enumerate(w[131], 1) if p][:99]
    assert len(end) == 99
    for step, stop in enumerate(end):
        q = [(131, stop)]
        while q:
            u, e = q.pop()
            if reached[u] >= e:
                continue
            for p, v in w[u][reached[u] : e]:
                if p:
                    q.append((v, issues[v, u][got[v, u]]))
                    got[v, u] += 1
                    credits[u] += 1
            reached[u] = e
        for u in w:
            history[u][step] = credits[u]
    return w[131][: end[-1]], {u: bytes(h) for u, h in history.items()}, reached


def archived(name, digest):
    raw = decompress((HERE / (name + ".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def warning(d):
    cases = archived(
        "warning", "da6c119403a0f1b9db9db455ae24b82f843be39227682eb0a30134983403e55d"
    )
    peers = {
        18: archived(
            "peer18", "516055cfd89525620642bf6a43407bb4070d8ae305d45bf172f8f8d32e0fa47d"
        ),
        0: archived(
            "peer0", "2eaaaac976540de9b3c3b28ac0c393d5cceae7b9255b0d183f51a25a59e5db16"
        ),
    }
    assert len(cases) == 90 and all(cases.keys() == u.keys() for u in peers.values())
    panel = dict(d, cases=cases)
    hits = Counter()
    histories = defaultdict(set)
    pair = {}
    peer0 = defaultdict(set)
    for key, row in cases.items():
        if key in ("27", "31"):
            old = d["cases"]["early-" + key]
            assert (
                row["words"] == old["words"]
                and row["marks"]["168"] == old["marks"]["168"]
            )
        w = decode(panel, key)
        h = w[131]
        c, j = row["trigger"]
        before = [i for i, (p, _) in enumerate(h) if p][117 - 24]
        assert before < j and all(p for p, _ in h[before:j]) and not h[j][0]
        assert c == 117 + j - 1 - before
        word, m, limits = reports(w)
        assert word.count((1, 170)) == 28
        target = credit(w, 29)
        assert target in (123, 124)
        for u in (168, 18, 0):
            reg = row["marks"]["168"] if u == 168 else peers[u][key]
            start = d["roster"][str(u)][2]
            assert m[u] == bytes(max(0, t - start) for t in reg["131"][:99])
        delivered = tuple(row["marks"]["168"]["131"][:99])
        histories[word, delivered].add(target)
        peer0[m[0]].add(target)
        hits[key.count("-"), delivered[-1], target] += 1
        if key in ("0-0", "0-12"):
            pair[key] = (
                word,
                m,
                target,
                {u: w[u][: limits[u]] for u in (131, 96, 168, 170, 135)},
            )
        if key == "44":
            assert w[135][1] == (0, 170) and w[135][193:195] == ((1, 170), (0, 170))
            assert w[135][:194].count((0, 170)) == 32
        dates("warning-" + key, w, d["sink"])
    assert hits == {
        (1, 87, 123): 36,
        (1, 87, 124): 15,
        (1, 86, 123): 15,
        (1, 88, 124): 12,
        (0, 87, 124): 9,
        (0, 88, 124): 2,
        (0, 86, 123): 1,
    }
    assert len(histories) == 49 and sum(len(v) == 2 for v in histories.values()) == 5
    assert len(peer0) == 90
    a, b = pair["0-0"], pair["0-12"]
    assert a[0] == b[0] and a[3] == b[3] and (a[2], b[2]) == (124, 123)
    for u in (96, 168, 170, 135):
        assert a[1][u] == b[1][u]
    for u in set(a[1]) | set(b[1]):
        n = 56 if u % 2 else 58
        assert a[1].get(u, bytes(99))[: n - 24] == b[1].get(u, bytes(99))[: n - 24]
    for u, t, left, right in [(3, 56, 44, 43), (18, 58, 25, 22), (0, 58, 58, 55)]:
        assert (a[1][u][t - 24], b[1][u][t - 24]) == (left, right)
    print(
        "168 forecast passes on 10/10 new singles and 42/78 pairs. First even split at 58. Observer 0 traces",
        len(peer0),
    )


def dates(key, w, sink):
    e = compare(w, sink)
    for rule in ("uniform", "original", "revised"):
        if key == "warning-44" and rule == "original":
            for c, o, weak in ((58, 180, True), (60, 181, False)):
                try:
                    three(e, w[135], c, o, 96, rule, weak)
                except AssertionError as exc:
                    u, x, y, z, h, prev, v = exc.args[0]
                    assert (u, h, z, v - prev) == (135, 135, 195, -114)
                else:
                    raise AssertionError("Missed reversed order at buyer 44")
            continue
        a, _, t = three(e, w[135], 58, 180, 96, rule, True)
        three(e, w[135], 60, 181, 96, rule)
        if key == "count-12":
            assert (135, 30, 34, 205) in e and (131, 30, 34, 204) in e
            assert w[135][204][0] and w[135][:205].count((0, 170)) == 34
            assert a[30] == t[205]
        if key == "two-46-71":
            assert (131, 27, 32, 192) in e
            assert w[135][191] == (0, 100) and w[135][:192].count((0, 170)) == 32
            assert a[27] == t[192]
    return e


def check():
    d = read()
    pairs(d)
    print("131 at 117 and 121, three reporting peers, both controls passed")
    stats = Counter()
    for key, row in d["cases"].items():
        w = decode(d, key)
        events = dates(key, w, d["sink"])
        if key.startswith(("count-", "station-")):
            station = key.split("-")[1] if key.startswith("station-") else "100"
            assert (
                row["trigger"]
                == {
                    "100": [182, 285],
                    "50": [236, 350],
                    "135": [119, 195],
                    "174": [88, 151],
                }[station]
            )
            bound(key, events)
        elif key.startswith(("one-", "flip-", "two-")):
            predict(d, key, w, pulses(events)[0], stats)
    assert stats == {
        (194, True): 27,
        (196, True): 32,
        (196, False): 13,
        (200, True): 1,
        (200, False): 5,
    }
    print("12 ordinary + 12 reversed. Further 78 predictions", stats)
    print(
        "12 single-history bounds checked. All three price rules pass on 120 settings."
    )
    warning(d)
    old = run_path(str(HERE.parent / "balance.py"))["D"]
    size = 0
    for name in ("within", "concentrated", "funded", "four_reports", "peers"):
        for key, w, row, _ in old["panels"](name):
            dates(key, w, row["sink"])
            size += 1
    assert size == 78
    print("All three price rules also pass on the earlier", size)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
