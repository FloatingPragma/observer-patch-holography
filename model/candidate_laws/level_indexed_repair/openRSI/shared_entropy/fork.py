"""One release in a loop supplies both entry choices and their continuations."""

from collections import Counter
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[1]
EX = run_path(str(LAW / "openRSI/shared_entropy/exits.py"))
CORE = (0, 7, 33, 65)
RING = CORE + (2, 38, 37, 96)
FEED = (60, 63, 58, 53)
SITES = RING + FEED
X = 640
D = {
    0: (33, 7, 65),
    7: (2, X, 0),
    33: (96, 38, 0),
    65: (0, X, X),
    2: (X, 7, 37),
    38: (X, 37, 33),
    37: (2, 38, 60),
    96: (X, X, 33),
    60: (37, 63, X),
    63: (58, 60, X),
    58: (53, 63, X),
    53: (X, X, 58),
}
N = 2071
BUDGET = 81 * 4200
CASES = ((2026, True), (2026, False), (1477, True))
DIGEST = "e23b9e5e5d13657de52152405e054728934c7e33d8f943a62a5cd262e773ee99"


def acquire():
    import numpy as np

    sys.path.insert(0, str(LAW))
    from engine import Settlement
    from opening import prepare

    rows = []
    ids = list(SITES)
    for seed, reverse in CASES:
        a = prepare(2, seed=seed, reverse_priority=reverse)
        assert a.active[ids].all() and a.sink == X
        active = np.zeros_like(a.active)
        active[ids] = True
        near = np.full_like(a.near, X)
        priority = np.full_like(a.priority, -1)
        for u in ids:
            near[u] = [v if v in SITES else X for v in a.near[u]]
            assert tuple(near[u]) == D[u]
            peers = [v for v in a.priority[u] if v in SITES]
            priority[u, : len(peers)] = peers
        stock = active.astype(np.int32)
        stock[53] += BUDGET
        mask = np.zeros_like(a.mask)
        mask[53] = 1
        opening = replace(
            a,
            active=active,
            near=near,
            priority=priority,
            stock=stock,
            mask=mask,
            bea=37,
        )
        bank = Settlement(opening).advance()
        assert bank.settled and bank.stock[X] == BUDGET and np.all(bank.stock[ids] == 1)
        other = Settlement(opening).advance(reverse=True)
        assert other.settled and np.array_equal(bank.tape, other.tape)
        rows.append(
            [
                seed,
                reverse,
                a.hand[ids].tolist(),
                priority[ids].tolist(),
                [bank.words(u).tobytes().hex() for u in ids],
            ]
        )
    return json.dumps(rows, separators=(",", ":")).encode()


def trip(last):
    h = dict(zip(RING, last, strict=True))
    route = []
    u = 37
    while u in h:
        h[u] = (h[u] + 1) % 3
        route.append((u, h[u]))
        u = D[u][h[u]]
        assert len(route) <= 17
    assert u in (60, X)
    return tuple(h.values()), tuple(route)


def tree(last):
    previous = {u: D[u][d] for u, d in zip(RING, last, strict=True)}
    for u in RING:
        seen = set()
        while u in previous:
            if u in seen:
                return False
            seen.add(u)
            u = previous[u]
    return True


def select(last):
    two, thirty_eight, _, ninety_six = last[4:]
    return two == 0 and thirty_eight == 1 and ninety_six != 2


def first_path(p):
    a = next(i for i, (u, _) in enumerate(p) if u in CORE)
    b = next((i for i in range(a, len(p)) if p[i][0] not in CORE), len(p))
    return p[a:b]


def census(rows):
    # Each choice of previous collector door at 96 gives the same complete
    # two-buyer sample. Compare the route up to the first departure only.
    selected = Counter()
    answers = Counter()
    hist = Counter()
    pairs = {}
    five = Counter()
    for last, p in rows:
        if not select(last):
            continue
        b = {0: 33, 2: 7}[last[6]]
        k = last[7]
        s = tuple((d + 1) % 3 for d in last[:4])
        path = first_path(p)
        assert path == EX["R"][s, b][0]
        selected[s, b, k] += 1
        hist[path] += 1
        y = (33, 1) in p
        answers[b, k] += y
        pairs.setdefault((s, b), {})[k] = y
        if tuple(u for u, d in path) == (7, 0, 65, 0, 33):
            five[path[-1][1], k, y] += 1
    assert five == {(0, 0, False): 1, (0, 1, True): 1, (1, 0, True): 1, (1, 1, True): 1}
    assert selected == Counter(product(EX["V"]["OPENINGS"], (7, 33), (0, 1)))
    assert hist == Counter({p: 2 * c for p, c in EX["Q"].items() if p[0][0] in (7, 33)})
    assert answers == {(7, 0): 11, (7, 1): 22, (33, 0): 21, (33, 1): 42}
    assert Counter((z[0], z[1]) for z in pairs.values()) == {
        (False, False): 44,
        (False, True): 32,
        (True, True): 32,
    }
    return answers


def windows(rows, u, length, flag=None, only=False):
    tape, offsets = [], []
    for last, p in rows:
        offsets.append(len(tape))
        src = 60
        for v, d in p:
            if v == u:
                tape.append(src if flag is None else src == flag)
            src = v
    assert length <= len(tape)
    m = len(tape)
    tape *= 2
    for (last, p), position in zip(rows, offsets, strict=True):
        if not only or select(last):
            yield tuple(tape[m + position - length : m + position]), last, p


def decoder(rows, n, target, *args, **kw):
    def samples(k):
        return [
            (bits, target(s, p)) for bits, s, p in windows(rows, *args, length=k, **kw)
        ]

    short = samples(n - 1)
    assert len(set(short)) > len(dict(short))
    full = samples(n)
    out = dict(full)
    assert len(set(full)) == len(out)
    return out


def proof():
    check = run_path(str(LAW / "openRSI/community/paired/feeder.py"))["visit"]
    for orientation in product((-1, 1), repeat=3):
        assert check(orientation) in (270, 284, 292)
    all_trips = {s: trip(s) for s in product(range(3), repeat=8)}
    assert max(len(p) for s, p in all_trips.values()) == 17
    rooted = {s for s in all_trips if tree(s)}
    assert len(rooted) == N
    outside = set(all_trips) - rooted
    for _ in range(17):
        assert outside
        outside = {all_trips[s][0] for s in outside} - rooted
    assert not outside
    s = start = min(rooted)
    rows = []
    while s in rooted:
        rooted.remove(s)
        t, p = all_trips[s]
        rows.append((s, p))
        s = t
    assert not rooted and s == start
    readings = Counter(u for _, p in rows for u, _ in p)
    assert tuple(readings[u] // 3 for u in RING) == (
        135,
        168,
        192,
        45,
        369,
        377,
        939,
        64,
    )
    assert all(readings[u] % 3 == 0 for u in RING)
    print("Selected successes from 54 each", census(rows))
    exact = decoder(rows, 95, lambda s, p: s, 37)
    assert len(exact) == N
    decoder(rows, 95, lambda s, p: (33, 1) in p if select(s) else None, 37)
    decision = decoder(
        rows, 99, lambda s, p: (33, 1) in p if select(s) else None, 37, flag=60
    )
    assert len(decision) == 2051
    local = decoder(rows, 5, lambda s, p: s[-1], 33, flag=96, only=True)
    assert len(local) == 4 and all(k == int(not any(bits)) for bits, k in local.items())

    # When the four reports and the branch are supplied, a message from
    # 0 can replace the missing door of 96. Even all sender names need 41.
    def augmented(n, flag):
        return [
            ((s[:4], s[6], w), (33, 1) in p)
            for w, s, p in windows(rows, 0, n, flag=flag, only=True)
        ]

    short = augmented(40, None)
    assert len(set(short)) > len(dict(short))
    hub = dict(augmented(41, 33))
    assert len(hub) == 216
    # Without the other reports, the entire local prefix at 0 can repeat.
    a = (2, 0, 2, 1, 0, 1, 2, 0)
    b = (2, 1, 0, 1, 0, 1, 2, 1)
    assert rows[12][0] == a and rows[19][0] == b and select(a) and select(b)
    assert not any(u == 0 for _, p in rows[12:19] for u, d in p)
    assert (33, 1) not in rows[12][1] and (33, 1) in rows[19][1]
    return exact, decision, local, hub


def read(row, decoders):
    exact, decision, local, hub = decoders
    seed, reverse, initial, priority, lines = row
    inlet = dict(zip(SITES, priority, strict=True))
    h = dict(zip(SITES, initial, strict=True))
    books = {u: bytes.fromhex(w) for u, w in zip(SITES, lines, strict=True)}
    for u in SITES:
        assert sorted(v for v in inlet[u] if v != -1) == sorted(
            v for v in D[u] if v != X
        )
        assert all(8 <= c <= 13 for c in books[u])
        issues = [c - 8 for c in books[u] if c < 11]
        assert all(k == (h[u] + j) % 3 for j, k in enumerate(issues))
        for d, v in enumerate(D[u]):
            if v != X:
                assert issues.count(d) == books[v].count(11 + inlet[v].index(u))
        assert 2 * len(issues) - len(books[u]) == (BUDGET if u == 53 else 0)
    assert (
        sum(books[u].count(8 + k) for u in SITES for k, v in enumerate(D[u]) if v == X)
        == BUDGET
    )

    # Process actual entries to 37. Issue-to-receipt ordinal matching and
    # the separation lemma give complete chains, including any later re-entry.
    cursor = Counter()
    last = {}
    receipts = {u: [] for u in RING}
    rows = []
    predictions = 0
    while cursor[37] < len(books[37]):
        test = len(rows) >= 17 + N
        if test:
            prefix = receipts[37]
            predicted = exact[tuple(prefix[-95:])]
            answer = decision[tuple(v == 60 for v in prefix[-99:])]
            assert predicted == tuple(last[u] for u in RING)
            if select(predicted):
                assert local[tuple(v == 96 for v in receipts[33][-5:])] == predicted[-1]
                context = (
                    predicted[:4],
                    predicted[6],
                    tuple(v == 33 for v in receipts[0][-41:]),
                )
                assert hub[context] == answer
            predictions += 1
        before = tuple(last.get(u) for u in RING)
        u, src, p = 37, 60, []
        while u in RING:
            j = cursor[u]
            rx, tx = books[u][j : j + 2]
            assert rx == 11 + inlet[u].index(src) and 8 <= tx <= 10
            receipts[u].append(src)
            cursor[u] += 2
            last[u] = tx - 8
            p.append((u, tx - 8))
            src, u = u, D[u][tx - 8]
        assert u in (60, X)
        rows.append((before, tuple(p)))
        if test:
            assert answer == ((33, 1) in p if select(before) else None)
            assert trip(predicted)[1] == tuple(p)
    assert all(cursor[u] == len(books[u]) for u in RING)
    assert len(rows) == (7480 if seed == 2026 else 7481)
    assert predictions == len(rows) - 17 - N
    tested = rows[17 + N : 17 + 2 * N]
    assert len({s for s, p in tested}) == N
    census(tested)
    print(seed, reverse, "entries", len(rows), "forecasts", predictions)


def main():
    decoders = proof()
    if sys.argv[1:] == ["--proof"]:
        return
    path = HERE / "fork.json.gz"
    if sys.argv[1:]:
        raw = acquire()
        print("Archive", sha256(raw).hexdigest(), flush=True)
        if sys.argv[1:] == ["--record"] and not path.exists():
            with path.open("xb") as f:
                f.write(compress(raw, mtime=0))
        assert raw == decompress(path.read_bytes())
    raw = decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    for data, pair in zip(json.loads(raw), CASES, strict=True):
        assert tuple(data[:2]) == pair
        read(data, decoders)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in (
        [],
        ["--proof"],
        ["--record"],
        ["--acquire"],
    ):
        raise SystemExit("Use assertions. --record creates only a missing archive.")
    main()
