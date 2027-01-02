"""Forecast the markers from earlier unlabelled contacts. See TWO_POSTINGS.md."""

from bz2 import decompress
from collections import defaultdict, Counter
from hashlib import sha256
from itertools import product, combinations
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "listener.py"))
A = D["A"]
K, L, R, X, Y, V = 4025, 4224, 4228, 4433, 4437, 4646
SIX = (4230, 4646, 4650, 4232, 4640, 4652)
GAPS = {
    (4228, 4646): (4, 9),
    (-4228, 4228): (4, 3),
    (-4228, 4650): (5, 4),
    (-4650, -4228): (0, 0),
}


def forecast(a, x, y):
    if y == -4650:
        n = int(a == 4230) + int(x > 0)
        date = (11, 14, 13)[n]
        return 11, 11, date, date
    if y == 4650:
        return 9, 14, 10, 14
    assert y in (4228, 4646)
    return (10, 14, 11, 14) if a == 4230 else (10, 14, 9, 18)


def before(w, match, u, i, omit=()):
    # Strict predecessors of posting i (zero-based). No edge through an omitted observer.
    todo = [(u, i - 1)]
    lengths = defaultdict(int)
    while todo:
        v, j = todo.pop()
        if v in omit or j < lengths[v]:
            continue
        for k in range(lengths[v], j + 1):
            if w[v][k] % 8 >= 3:
                todo.append(match[v, k])
        lengths[v] = j + 1
    return lengths


def order(w, m, pair, rev):
    def send(u):
        return next(i for i, b in enumerate(w[u]) if b % 8 < 3 and b & 64)

    i, j = send(L), send(R)
    lr = before(w, m, R, j)[L] > i
    rl = before(w, m, L, i)[R] > j
    assert not (lr and rl)
    if pair == (4, 9):
        assert (i + 1, j + 1) == (26, 24) and rl
        assert m[K, 38] == (R, 24) and m[L, 23] == (K, 41)
        early, late = R, L
    elif pair == (4, 3):
        assert (i + 1, j + 1) == (26, 32) and lr
        assert m[K, 42 if rev else 43] == (L, 26) and m[R, 30 if rev else 28] == (K, 44)
        early, late = L, R
    else:
        return
    # Same copy can reach the later issue via K or via the selected door.
    origin = D["ancestors"](w, m, (late, send(late)), 64)
    assert any(u == K for u, q in origin)
    v = X if late == L else Y
    alt = [
        m[late, q]
        for q, b in enumerate(w[late][: send(late)])
        if b % 8 >= 3 and b & 64 and m[late, q][0] == v
    ]
    assert alt and all(
        not any(h == K for h, k in D["ancestors"](w, m, e, 64)) for e in alt
    )
    assert not any(u == K for u, q in D["ancestors"](w, m, (early, send(early)), 64))
    # The selected receipts (as opposed to marked issues) lose comparability
    # upon switching receipt priority.
    arrivals = {}
    for u, v in ((L, X), (R, Y)):
        arrivals[u] = next(
            i for i, b in enumerate(w[u]) if b % 8 >= 3 and b & 64 and m[u, i][0] == v
        )
    assert (before(w, m, late, arrivals[late])[early] > arrivals[early]) == (not rev)
    assert before(w, m, early, arrivals[early])[late] <= arrivals[late]


def certify(w, match, links, slots, mute, rev):
    def sign(u, b):
        j = b % 8
        return -links[u][j] if j < 3 else slots[u][j - 3]

    def at(u, k):
        return sign(u, w[u][k - 1])

    p = at(Y, 7)
    q = at(Y, 8)
    pair = GAPS[tuple(sorted((p, q)))]
    predicted = forecast(at(4027, 3), at(X, 8), p)
    l1, l2, r1, r2 = predicted
    assert pair == (l2 - l1, r2 - r1)
    assert (l1, l2) == (
        (11, 11) if at(V, 4) < 0 else (9, 14) if at(V, 6) > 0 else (10, 14)
    )
    issues = [sign(X, b) for b in w[X]]
    change = min(issues.index(-4642, 10), issues.index(4642))
    assert before(w, match, X, change, {K, L, R})[V] >= 6
    assert (
        (issues.index(-4642, 10) < issues.index(4642)) == (at(V, 6) > 0) == (p == 4650)
    )
    cuts = []
    dates = []
    for u, v in ((L, X), (R, Y)):
        for b in (64, 128):
            if mute and b == 128:
                assert not any(k & b for k in w[u])
                continue
            i = D["first"](w, u, 3 + slots[u].index(v), b)
            j = D["first"](w, v, links[v].index(u), b)
            assert match[u, i] == (v, j)
            dates.append(D["date"](w, slots, u, i))
            if b == 64:
                cut = before(w, match, v, j, {K})
                assert all(cut[a] >= n for a, n in ((4027, 3), (X, 8), (Y, 8), (V, 6)))
                assert before(w, match, v, j, {K, L, R})[Y] >= 8
                cuts.append(cut)
    assert tuple(dates) == (predicted[::2] if mute else predicted)
    order(w, match, pair, rev)
    eligible = {
        (u, i): w[u][i]
        for u, n in cuts[0].items()
        if u not in (K, L, R)
        for i in range(min(n, cuts[1][u]))
    }
    return pair, predicted, eligible


def minimum(rows, rev):
    # Give a proposed alternative even the high bits of each signed posting.
    cols = sorted(set.intersection(*(set(c) for a, b, c in rows)))
    assert len(cols) == 69

    def correct(keys, target):
        ans = {}
        for a, b, c in rows:
            v = (a, b)[target]
            if v != ans.setdefault(tuple(c[k] for k in keys), v):
                return False
        return True

    if not rev:
        assert not any(correct([k], 0) for k in cols)
    else:
        assert correct([(Y, 6)], 0)
        assert not any(correct(ks, 1) for ks in combinations(cols, 2))


def reduced(base, links, slots, filled, triples=18):
    # A continuously supplied sender. Compute the required budget in parallel.
    active = {K: 3}
    jobs = Counter()
    first = {}
    labels = {u: b for u, (_, _, b) in base.items() if b}
    words = defaultdict(bytearray)
    match = {}
    received = 0
    required = 0
    for step in range(1, 2 * triples + 1):
        incoming = defaultdict(list)
        for u, n in active.items():
            assert 1 <= n <= 3
            for _ in range(n):
                k = (base[u][1] + jobs[u]) % 3
                v = links[u][k]
                jobs[u] += 1
                if u == K:
                    required = max(required, jobs[u] - received)
                if v in links:
                    incoming[v].append((u, len(words[u]), labels.get(u, 0)))
                words[u].append(k + 8 * labels.get(u, 0))
        active = {}
        for u, arr in incoming.items():
            owes = int(u not in first and base[u][0] == 0 and u not in filled)
            first.setdefault(u, step)
            for v, i, b in sorted(arr, key=lambda r: slots[u].index(r[0])):
                match[u, len(words[u])] = (v, i)
                words[u].append(3 + slots[u].index(v) + 8 * b)
                labels[u] = labels.get(u, 0) | b
            if u == K:
                received += len(arr)
            elif len(arr) > owes:
                active[u] = len(arr) - owes
        if step % 2 == 0:
            active[K] = 3
    assert jobs[K] == 3 * triples
    return words, match, first, required


def cone(links, base, slots):
    vacant = {u for u, row in base.items() if not row[0]}
    assert len(vacant) == 59 and set(SIX) <= vacant
    first = reduced(base, links, slots, vacant)[2]
    for u, limit in [(X, 38), (Y, 36), (K, 38), (4027, 36), (V, 37), (L, 39), (R, 37)]:
        queue = [u]
        dist = {u: 0}
        for v in queue:
            for z in links[v]:
                if z in links and z not in dist:
                    dist[z] = dist[v] + 1
                    queue.append(z)
        assert min(
            (first[v] + dist[v], v) for v in vacant - set(SIX) if v in first
        ) == (limit, 4654)


def check():
    raw = decompress(A["FILE"].read_bytes())
    assert sha256(raw).hexdigest() == D["DIGEST"]
    sink, links, hand, _, loads, menu, _ = A["R"]["A"]["load"]()
    for (mute, rev), row in zip(
        product((False, True), repeat=2), json.loads(raw), strict=True
    ):
        assert row[:4] == [474962, mute, rev, [6278, 5382, 894, 5084, 5088]]
        slots = {
            u: sorted((v for v in vs if v != sink), reverse=rev)
            for u, vs in links.items()
        }
        bits = dict(zip(row[3], (1, 2, 4, 8, 0 if mute else 16), strict=True))
        base = {u: [int(u not in loads), hand[u], bits.get(u, 0)] for u in links}
        lane = 0
        for g, posts in zip(
            [menu["low"]] + [Counter(g) for g in A["R"]["common"]()],
            row[4],
            strict=True,
        ):
            _, _, lane = D["replay"](links, slots, base, g, posts, lane)
        cone(links, base, slots)
        exact = {}
        budgets = Counter()
        for activation in product((False, True), repeat=6):
            arm = tuple(v for v, k in zip(SIX, activation) if k)
            w, m, _, need = reduced(base, links, slots, arm)
            exact[arm] = (w, certify(w, m, links, slots, mute, rev))
            assert (
                exact[arm][1][:2] == exact[tuple(v for v in arm if v in SIX[:3])][1][:2]
            )
            budgets[need] += 1
        assert budgets == {28: 48, 27: 16}
        observed = []
        for (n, g), (budget, arm, posts) in zip(A["settings"](), row[5], strict=True):
            assert (n, g) == (budget, arm)
            state = {u: s.copy() for u, s in base.items()}
            for u in arm:
                state[u][0] = 1
            w, m, _ = D["replay"](links, slots, state, {K: n}, posts, 1, 40)
            item = certify(w, m, links, slots, mute, rev)
            expected, goal = exact[tuple(arm)]
            assert item == goal and all(w[u].startswith(t) for u, t in expected.items())
            if budget == 60:
                observed.append(item)
        if not mute:
            minimum(observed, rev)
    print(
        "Two gaps, four dates. 64 reduced cases, all 59 variable loads. Full-turn budget 28."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
