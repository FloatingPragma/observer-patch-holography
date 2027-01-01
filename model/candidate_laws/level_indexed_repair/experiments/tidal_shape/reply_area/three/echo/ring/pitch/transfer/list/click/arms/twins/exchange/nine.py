"""A continuing three-issue job on the relay's own intake clock."""

from collections import Counter, defaultdict
from itertools import groupby
from dataclasses import replace
from pathlib import Path
from runpy import run_path
from gzip import compress, decompress
from hashlib import sha256
import json
import sys

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "panel.py"))
P, C, IDS = (D[k] for k in ("P", "C", "IDS"))
OUT = HERE / "nine.json.gz"
TURNS = 160
BUDGET = {
    "complete": 120,
    "delay": 120,
    "once": 120,
    "small": 33,
    "late-small": 33,
    "test": 37,
    "late-test": 37,
}
POLICIES = tuple(BUDGET)


def lag(policy):
    return int(policy in ("delay", "late-small", "late-test"))


def due(policy, i, start, count):
    q = i - start - lag(policy)
    if q <= 0:
        return 0
    return (
        3 - count if policy in ("complete", "delay") else BUDGET[policy] * int(q == 1)
    )


def take(M, a, idx, key, single, policy, rev):
    A, N = M["A"], M["N"]
    pr, pair, h, first = key
    _, _, relay, _, _, sponsor = D["outside"](pair)
    i = int(idx[relay])
    h0 = a.hand.copy()
    s0 = a.stock.copy()
    for j, v in enumerate(IDS):
        h0[idx[v]] = h[j]
        s0[idx[v]] = int(v not in pair)
    b = N["reserve"](N["Settlement"](replace(a, hand=h0, stock=s0)), [idx[single]])
    A["FUND"](b, [idx[single]], reverse=rev)
    assert b.settled and not b.debit.any() and not b.credit.any()
    x, y = (int(idx[u]) for u in (first, 59 - first))
    budget = {x: 600, y: 600, i: BUDGET[policy]}
    r = N["reserve"](b, budget)
    offset = (first - int(r.progress[0])) % 2
    A["FUND"](r, {x: 600}, limit=1 + offset, reverse=rev)
    assert r.debit[x] == 3 and not r.debit[y]
    # Stop after delivery to the relay. Each group has one sponsor receipt.
    slot = 3 + list(a.priority[i]).index(idx[sponsor])
    start = None
    left = BUDGET[policy]
    pc = 0
    out = []
    for j in range(1, TURNS + 1):
        if j == 1 and sponsor != first:
            A["FUND"](r, {y: 600}, limit=1, reverse=rev)
        credit = int(r.credit[i])
        count = credit - pc
        pc = credit
        book = r.words(i)
        assert (
            1 <= count <= 3
            and list(book[-count:]).count(slot) == 1
            and all(x >= 3 for x in book[-count:])
        )
        if start is None and j >= 25 and count == 3:
            start = j
        pay = min(left, due(policy, j, start, count)) if start else 0
        add = {y: 600} if j == 1 and sponsor == first else {}
        if pay:
            out.append([len(book), pay])
            add[i] = pay
            left -= pay
        advance = 2 if j < TURNS else int(sponsor == first)
        if add:
            A["FUND"](r, add, limit=advance, reverse=rev)
        elif advance:
            r.advance(limit=advance, reverse=rev)
    assert not r.remaining and not left and r.debit[x] == r.debit[y] == 3 * TURNS
    assert all(r.funding_log[i, pos] == (n,) for pos, n in out)
    return [
        out,
        [r.words(idx[v]).tobytes().hex() for v in IDS],
        [r.front[j, : int(r.credit[idx[v]])].tolist() for j, v in enumerate((40, 19))],
    ]


def acquire():
    M = run_path(str(HERE / "pulse.py"))
    A = M["A"]["R"]
    for key in D["singles"]():
        a, idx = A["SWAP"](A["A"]["apparatus"](key[0]), 40, 19)
        for single in key[1]:
            for policy in POLICIES:
                args = M, a, idx, key, single, policy
                row = take(*args, False)
                assert take(*args, True) == row
                yield [*key, single, policy, *row]


def native():
    data = json.dumps(list(acquire()), separators=(",", ":")).encode()
    print("Native", len(data), sha256(data).hexdigest(), flush=True)
    if "--record" in sys.argv:
        with OUT.open("xb") as f:
            f.write(compress(data, mtime=0))
    assert data == decompress(OUT.read_bytes())


SHA = "36dbe98683091b89732e04858e2a4f92fe24f858e279f96b8848c20769dd1ebf"


def records():
    raw = decompress(OUT.read_bytes())
    assert sha256(raw).hexdigest() == SHA
    return json.loads(raw)


def replay(key, single, policy):
    pr, pair, h, first = key
    home, near, relay, other, _, sponsor = D["outside"](pair)
    hands = dict(zip(IDS, h))
    stock = {
        u: int(u not in pair or u == single) + int(u in (19, 40)) * 600 for u in IDS
    }
    doors = dict(zip(IDS, P["NEAR"]))
    slots = P["slots"](pr)
    lanes = [[u for u in IDS if u % 2 == j] for j in (0, 1)]
    out = {u: bytearray() for u in IDS}
    grants = []
    start = None
    intake = 0
    left = BUDGET[policy]
    snapshots = []
    for half in range(2 * TURNS):
        got = defaultdict(list)
        for u in lanes[(first + half) % 2]:
            for _ in range(min(3, stock[u] - 1)):
                d = hands[u]
                v = doors[u][d]
                out[u].append(d)
                hands[u] = (d + 1) % 3
                stock[u] -= 1
                if v != 42:
                    got[v].append(u)
        for v, g in got.items():
            stock[v] += len(g)
            out[v].extend(sorted(3 + slots[v].index(u) for u in g))
            if v == relay:
                intake += 1
                if start is None and intake >= 25 and len(g) == 3:
                    start = intake
                if start:
                    n = min(left, due(policy, intake, start, len(g)))
                    if n:
                        stock[v] += n
                        left -= n
                        grants.append([len(out[v]), n])
        if sponsor in got[relay]:
            snapshots.append(tuple((stock[u], hands[u]) for u in IDS[1:7]))
    assert intake == TURNS and not left
    return tuple(bytes(out[u]) for u in IDS), grants, snapshots


def decode(key, books):
    pr, pair, h, first = key
    home, near, relay, other, _, sponsor = D["outside"](pair)
    slot = P["slots"](pr)[relay]
    labels = (sponsor, pair[1], other)
    rows = []
    groups = groupby(books[IDS.index(relay)], lambda x: x >= 3)
    for incoming, g in groups:
        assert incoming
        g = tuple(g)
        out, jobs = next(groups, (False, ()))
        assert not out and g.count(3 + slot.index(sponsor)) == 1
        rows.append(
            (*[g.count(3 + slot.index(u)) for u in labels[1:]], len(tuple(jobs)))
        )
    assert len(rows) == TURNS
    j = next(i for i, (x, y, z) in enumerate(rows, 1) if i >= 25 and x and y)
    w = books[IDS.index(home)]
    home_returns = [0] * (TURNS + 1)
    paid = 0
    for x in w:
        if x < 3:
            paid += 1
        else:
            assert paid % 3 == 0
            home_returns[paid // 3] += 1
    assert paid == 480
    return j, rows, home_returns


def word(data):
    return "".join(map(str, data))


def rotate(w, k):
    return w[k:] + w[:k]


def canonical(w):
    return min(rotate(w, k) for k in range(len(w)))


COMMON = "001010101"


def target(arm, delay):
    return (
        (COMMON, COMMON)
        if arm == 0
        else ("010101001" if delay else "010100101", COMMON)
    )


def failure(x, y, grant):
    # A zero incoming pair costs two units, one costs one and two cost zero.
    price = [2 - int(i) - int(j) for i, j in zip(x, y, strict=True)]
    cycles, residual = divmod(grant, sum(price))
    return 9 * cycles + next(i for i in range(1, 10) if sum(price[:i]) > residual)


def starts(w, n):
    return Counter(w[i : i + n] for i in range(99))


def trial(key, single, policy, grants, raw, f):
    b, g, snap = replay(key, single, policy)
    assert (
        b == tuple(map(bytes.fromhex, raw))
        and grants == g
        and C["reports"](key[0], b) == f
    )
    j, rows, times = decode(key, b)
    assert j in (25, 26, 27)
    at = j + lag(policy)
    sx, sy, jobs = map(word, zip(*rows[at:], strict=True))
    arm = key[1].index(single)
    x, y = target(arm, lag(policy))
    stop = failure(x, y, BUDGET[policy])
    assert sx[:stop] == (x * 13)[:stop] and sy[:stop] == (y * 13)[:stop]
    assert jobs[: stop - 1] == "3" * (stop - 1) and jobs[stop - 1] != "3"
    if policy in ("complete", "delay", "once"):
        assert stop == 109
        # Trigger counter and job lengths are separate clocks.
        prices = [2 - int(u) - int(v) for u, v in zip(x, y, strict=True)]
        assert sum(prices) == 10
        assert prices.count(0) == (4 if arm == 0 else (1 if lag(policy) else 2))
        assert sum(s for pos, s in grants) == 120
        if policy == "once":
            assert len(grants) == 1
        else:
            assert [s for pos, s in grants] == [s for s in prices if s] * 12
            cut = at + lag(policy)
            assert snap[cut : cut + 90] == snap[cut + 9 : cut + 99]
        assert times[61:115] == times[61:70] * 6
        returns = word(times[61:70])
        assert sum(times[61:70]) == 5
        assert canonical(returns) == (
            "001101011" if arm and lag(policy) else "010101011"
        )
        assert x == rotate(y, (3 if lag(policy) else 5) if arm else 0)
        assert all(
            w.count("1") == 4 and canonical(w) == canonical(COMMON) for w in (x, y)
        )
    return b, f, j, rows, times, stop


def read():
    data = {}
    count = Counter()
    for pr, pair, h, first, s, policy, grants, raw, f in records():
        key = pr, tuple(pair), tuple(h), first
        label = key, s, policy
        assert label not in data
        v = trial(key, s, policy, grants, raw, f)
        data[label] = v
        count[policy, pair.index(s), v[-1]] += 1
    assert len(data) == 280
    for key in D["singles"]():
        a, b = key[1]
        for s in (a, b):
            assert data[key, s, "once"] == data[key, s, "complete"]
        for policy in POLICIES:
            X, Y = (data[key, s, policy] for s in (a, b))
            j = X[2]
            assert j == Y[2]
            at = j + lag(policy)
            q, r = X[3], Y[3]
            assert q[: at + 1] == r[: at + 1] and q[at + 1] != r[at + 1]
            if BUDGET[policy] != 120:
                continue
            for side in (0, 1):
                left, right = (
                    tuple(w[side] for w in rows[at : at + 108]) for rows in (q, r)
                )
                assert all(starts(left, n) == starts(right, n) for n in range(1, 11))

            def joint(rows):
                return sum(i * j for i, j, _ in rows[at : at + 99])

            assert (joint(q), joint(r)) == (44, 11 if lag(policy) else 22)
    print("Native releases", len(data), "first incomplete jobs", dict(count))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    if "--native" in sys.argv:
        native()
    read()
