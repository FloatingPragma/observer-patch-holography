"""Count exterior completions by listening to a finite train of return payments."""

from collections import Counter, defaultdict
from dataclasses import replace
from fractions import Fraction as F
import gzip
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "pulse.py"))
A, S, L, R, M, P = (D[x] for x in ("A", "S", "L", "R", "M", "P"))
OUT = HERE / "openness.json.gz"
DIGEST = "963d30b326e58c928ebe0295e05e0b15bbd4cf0303c80b56bffe10730cbfeabd"


def starts():
    for c in L:
        for s in S:
            for j in (0, 3):
                yield c, s, 3, j


def acquire():
    base = run_path(str(HERE / "acquire.py"))["BANK"]["BASE"]
    engine = base["LAB"]
    a = base["make_opening"](2026, True, P).a
    rows = []
    for c, s, n, j in starts():
        h = a.hand.copy()
        h[A] = s
        mask = a.mask.copy()
        mask[c] = 1
        origin = engine["Settlement"](replace(a, hand=h, mask=mask)).advance()
        assert origin.settled and not origin.credit.any() and not origin.debit.any()
        seq = D["window"](c, n, j) + (0,) * 5
        bank = engine["reserve"](origin, Counter(seq))
        trial = []
        for k, u in enumerate(seq, 1):
            start = int(bank.debit[u] + bank.credit[u])
            engine["advance_reserved"](bank, {u: 1})
            assert bank.settled and bank.funding_log[u, start] == (1,)
            assert bank.stock[P["sink"]] == k and all(bank.stock[v] == 1 for v in A)
            if k >= 4:
                trial.append([bank.words(v).tobytes().hex() for v in A])
        assert not bank.remaining and len(bank.funding_log) == 9
        rows.append(trial)
    return json.dumps(rows, separators=(",", ":")).encode()


def ticks(word):
    return sum(x % 8 >= 3 for x in bytes.fromhex(word))


def inspect(raw, obs):
    replies = {}
    for key, trial in zip(starts(), json.loads(raw), strict=True):
        c, s, n, j = key
        h, _, _, r, state = obs[key]
        assert tuple(trial[0]) == r and len(trial) == 6
        h = h.copy()
        dial = []
        for before, after in zip(trial[:-1], trial[1:], strict=True):
            assert all(t.startswith(z) for z, t in zip(before, after, strict=True))
            h[R[state, 0][0]] += 1
            state = M[state][0]
            routes, credits = D["read"](after, c)
            assert Counter(D["plain"](p) for p in routes.elements()) == h
            dial.append(len(credits[0]) - ticks(before[0]))
        replies[key] = tuple(dial)
    return replies


def project(row, homes):
    return tuple(row[A.index(u)] for u in homes)


def test_stock(rows, replies, inside):
    full = Counter(rows.values())
    assert Counter(full.values()) == {1: 228, 2: 48}
    assert all(n == 1 + r.count("") for r, n in full.items())
    pair = Counter(project(r, inside) for r in rows.values())
    assert len(pair) == 159
    assert Counter(pair.values()) == {1: 76, 2: 43, 3: 16, 4: 17, 5: 3, 7: 1, 8: 3}
    summary = []
    for n in range(6):
        stock = {(r, replies[k][:n]) for k, r in rows.items()}
        assert len(stock) == (324 if n else 276)
        if n:
            assert Counter(project(r, inside) for r, v in stock) == pair
        by_clock = defaultdict(set)
        pooled = defaultdict(set)
        for key, r in rows.items():
            gaps = replies[key][:n]
            by_clock[r[0], gaps].add(project(r, inside))
            pooled[r[0], sum(gaps)].add(project(r, inside))

        def ambiguous(bins):
            return sum(len({pair[x] for x in v}) > 1 for v in bins.values())

        summary.append(
            (
                len(by_clock),
                ambiguous(by_clock),
                sum(len(v) > 1 for v in by_clock.values()),
                ambiguous(pooled),
            )
        )
    assert summary == [
        (141, 19, 56, 19),
        (231, 21, 44, 21),
        (303, 7, 14, 15),
        (321, 0, 2, 4),
        (321, 0, 2, 19),
        (324, 0, 0, 19),
    ]
    return pair


def event(row, replies):
    # At 0 a first entry which is an issue dates its own grant at credit zero.
    return int(row[0][:2], 16) % 8 < 3 and sum(replies[:2]) == 3


def contrast(c, obs, rows, replies, pair):
    a, b = D["roles"](c)
    inside = (a, b)
    outlets = {
        u: [i for i, v in enumerate(P["doors"][str(u)]) if v == P["sink"]]
        for u in inside
    }
    ref = Counter()
    steps = defaultdict(Counter)
    for k in rows:
        ref.update(D["labels"](k[0], obs[k])[2])
    assert len(ref) == 141
    changes = Counter()
    theta = Counter()
    prices = {}
    baseline = Counter()
    for s in S:
        if not D["gate"](c, s):
            continue
        i, j = (outlets[u].index(s[A.index(u)]) for u in inside)
        d = 1 + (P["doors"][str(c)].index(0) - s[A.index(c)]) % 3
        early = (c, s, 3, 0)
        late = (c, s, 3, 3)
        assert replies[early] == replies[late]
        r0, r1 = rows[early], rows[late]
        assert event(r0, replies[early]) == (i == j == 1) and not event(
            r1, replies[late]
        )
        x, y = project(r0, inside), project(r1, inside)
        assert all(ticks(z) == 1 for z in x + y)
        assert (x[0][:2], y[0][:2], x[1][:2], y[1][:2]) == ("03", "0b", "0b", "0b")
        assert (pair[x], pair[y]) == (2, 2 + i + 2 * j)
        prices[i, j, d] = (x, y)
        if d != 2:
            continue
        assert replies[early][0] == 0
        sign = 1 if i == j else -1
        changes[late] += sign
        changes[early] -= sign

    assert len(prices) == 8
    assert all(prices[i, j, 1] == prices[i, j, 2] for i in range(2) for j in range(2))
    assert len(set(z for (i, j, d), v in prices.items() if d == 2 for z in v)) == 8
    assert len(changes) == 8 and sum(changes.values()) == 0
    for k, v in changes.items():
        r = rows[k]
        theta[project(r, inside)] += v
        baseline[tuple(ticks(z) for z in r)] += v
        for h in range(1, 5):
            for sub in combinations(A, h):
                steps[sub][project(r, sub)] += v
        for p, mult in D["labels"](c, obs[k])[2].items():
            steps["path"][p] += mult * v
        steps["one"][r[0], replies[k][0]] += v
    assert not any(baseline.values())
    assert all(
        not any(v.values()) for sub, v in steps.items() if not set(inside) <= set(sub)
    )
    assert len(theta) == 8
    assert sum(changes[k] for k in changes if event(rows[k], replies[k])) == -1
    ratio = F(1)
    for x, v in theta.items():
        ratio *= F(pair[x]) ** (-v)
    assert ratio == F(6, 5)
    # 20 copies of each start. Compare products, no rounding in the sign.
    product = F(1)
    for x, v in theta.items():
        n = 20 * pair[x]
        product *= F(n**n, (n + v) ** (n + v))
    assert product > 1


def check():
    raw = gzip.decompress(OUT.read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    if sys.argv[1:]:
        assert acquire() == raw
    old = gzip.decompress(D["OUT"].read_bytes())
    assert sha256(old).hexdigest() == D["DIGEST"]
    obs = D["inspect"](old)
    rows = {k: obs[k][3] for k in starts()}
    replies = inspect(raw, obs)
    assert len(rows) == len(replies) == 324
    assert sum(event(r, replies[k]) for k, r in rows.items()) == 18
    for c in L:
        pair = test_stock(rows, replies, D["roles"](c))
        contrast(c, obs, rows, replies, pair)
    print(
        "One return count separates 324 trials. Three give each completion count. Five recover each pair."
    )
    print(
        "All three rotations: 141 frequencies fixed. Tick event loses one per 6480, pair entropy rises."
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--acquire"]):
        raise SystemExit("Use assertions. Add --acquire to reproduce the banks.")
    check()
