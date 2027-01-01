"""Infer arbitrary changes of funding order from one observer's return clock."""

from collections import Counter, defaultdict
from fractions import Fraction as F
import gzip
import json
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
TEST = run_path(str(HERE / "openness.py"))
D = TEST["D"]
L, S, A, P = (D[key] for key in ("L", "S", "A", "P"))
STARTS = [(c, s) for c in L for s in S]
PRIMES = (2, 3, 5, 7)


def basis(rows):
    # Rows are differences late minus early for one reading on each start.
    pivots = {}
    for row in rows:
        z = {k: F(v) for k, v in row.items() if v}
        while z:
            i = min(z)
            a = z[i]
            if i not in pivots:
                pivots[i] = {k: v / a for k, v in z.items()}
                break
            for k, v in pivots[i].items():
                diff = z.get(k, 0) - a * v
                if diff:
                    z[k] = diff
                else:
                    z.pop(k, None)
    return list(pivots.values())


def exponent(m, p):
    assert 1 <= m <= 8
    return sum(m % (p**i) == 0 for i in (1, 2, 3))


def records(obs, replies):
    m = defaultdict(lambda: defaultdict(Counter))
    counts = {
        c: Counter(TEST["project"](obs[k][3], D["roles"](c)) for k in TEST["starts"]())
        for c in L
    }
    late = defaultdict(list)
    for idx, (c, s) in enumerate(STARTS):
        for j, sign in ((0, -1), (3, 1)):
            key = c, s, 3, j
            v = obs[key]
            h = v[3][0]
            g = replies[key]
            assert (int(h[:2], 16) % 8 < 3) == (j == 0)
            if j:
                late[h, g[:2]].append(idx)
            for n in range(4):
                m[n][h, g[:n]][idx] += sign
            m["sum"][h, sum(g[:2])][idx] += sign
            for k, freq in zip(
                ("plain", "label", "source"), D["labels"](c, v)[:3], strict=True
            ):
                for path, q in freq.items():
                    m[k][path][idx] += q * sign
            for path, q in v[1].items():
                route = tuple((u, P["doors"][str(u)][d], tag) for u, d, tag in path)
                m["destination"][c, route][idx] += q * sign
            for w in L:
                pair = TEST["project"](v[3], D["roles"](w))
                n = counts[w][pair]
                for p in PRIMES:
                    m["log", w][p][idx] += exponent(n, p) * sign
                m["pair", w][pair][idx] += sign
    return m, late


def purchase(c, r):
    first = P["doors"][str(r)].index(P["sink"])
    if c == r:
        return ((r, first),)
    return ((c, P["doors"][str(c)].index(0)), (0, L.index(r)), (r, first))


def unresolved(m, late):
    assert Counter(map(len, late.values())) == {1: 144, 2: 9}
    pairs = {}
    for indices in late.values():
        if len(indices) == 1:
            continue
        x, y = sorted(indices)
        c, s = STARTS[x]
        other, t = STARTS[y]
        assert c == other
        (k,) = [i for i in range(4) if s[i] != t[i]]
        r = A[k]
        assert (
            r
            and t[k] == s[k] + 1
            and P["doors"][str(r)][s[k] : t[k] + 1] == [P["sink"]] * 2
        )
        pairs[c, r] = (x, y)
        for name in (2, "destination"):
            assert all(f[x] == f[y] for f in m[name].values())
    assert len(pairs) == 9
    for (c, r), (x, y) in pairs.items():
        for u, v in pairs:
            f = m["plain"][purchase(u, v)]
            assert f[y] - f[x] == int((u, v) == (c, r))
        for w in L:
            for p, f in m["log", w].items():
                assert f[y] - f[x] == int(c == w and r == D["roles"](w)[1] and p == 2)
    print(
        "Nine indistinguishable pairs. Each has a distinct unit change in one of nine path counts."
    )


def decode(late, records, observed, paths):
    """Return the 162 probability transfers from early to late.

    observed maps (0's original hex book, first two tick counts as a tuple)
    to frequency change. paths maps the nine numbered paths to changes in
    mean count per trial. The first two arguments come from records().
    """
    delta = [F(0)] * len(STARTS)
    hidden = []
    for key, indices in late.items():
        delta[indices[0]] = F(observed.get(key, 0))
        if len(indices) == 2:
            x, y = sorted(indices)
            c, s = STARTS[x]
            _, t = STARTS[y]
            (k,) = [i for i in range(4) if s[i] != t[i]]
            hidden.append((x, y, purchase(c, A[k])))
    for x, y, path in hidden:
        v = records["plain"][path]
        add = F(paths[path]) - sum(delta[i] * n for i, n in v.items())
        delta[x] -= add
        delta[y] += add
    return delta


def check_decoder(m, late):
    # Verify the linear inverse on each coordinate separately.
    for i in range(len(STARTS)):
        observed = {h: r.get(i, 0) for h, r in m[2].items() if i in r}
        paths = {
            purchase(c, a): m["plain"][purchase(c, a)].get(i, 0) for c in L for a in L
        }
        delta = decode(late, m, observed, paths)
        assert delta[i] == 1 and sum(abs(r) for r in delta) == 1


def compare(m):
    span = {k: basis(v.values()) for k, v in m.items()}

    def rows(*keys):
        return basis(row for k in keys for row in span[k])

    assert [len(span[k]) for k in range(4)] == [72, 117, 153, 162]
    assert len(span["sum"]) == 126
    assert (
        len(span["plain"]) == 39
        and len(span["label"]) == 84
        and len(span["source"]) == 99
    )
    assert len(rows(2, "plain")) == 162
    assert len(rows("source", 0)) == 99
    assert len(rows("source", 1)) == len(rows("source", "sum")) == 144
    for w in L:
        rates = ("log", w)
        for k, missing in [(0, 4), (1, 2), ("sum", 0), (2, 0)]:
            found = rows("source", k)
            assert len(basis(found + span[rates])) - len(found) == missing
        for k, missing in [("plain", 2), ("label", 1), ("source", 0)]:
            found = rows(k, "sum")
            assert len(basis(found + span[rates])) - len(found) == missing
    print("Order ranks for 0 through 3 inquiries: 72, 117, 153, 162.")
    print(
        "At fixed source and labelled path frequencies: 63 free directions. Two counts infer all, their sum misses 18."
    )


def costs(raw, obs):
    """Include every inquiry in the work table. Also test a silent-leaf cut."""
    V = D["V"]
    reference = Counter()
    offline = Counter()
    eligible = {}
    after = defaultdict(Counter)
    trials = list(TEST["starts"]())
    for k, trial in zip(trials, json.loads(raw), strict=True):
        c, s, _, j = k
        v = obs[k]
        reference.update(v[0])
        assert v[-1] == obs[c, s, 3, 3 - j][-1]
        if all(v[3]):
            offline.update(v[0])
            eligible[k] = v[3]
        tails = []
        for n, books in enumerate(trial):
            h, _ = D["read"](books, c)
            h.subtract(v[1])
            assert h.total() == n and min(h.values()) >= 0
            assert all(
                p[0][0] == 0 and all(tag == 1 for _, _, tag in p)
                for p, a in h.items()
                if a
            )
            tails.append(+h)
            after[n].update(Counter(D["plain"](p) for p in h.elements()))
        if j == 0:
            old = tails
        else:
            assert tails == old
    baseline = V["D"]["margins"](reference)[1]
    assert V["geometry"](reference)["volume2"] == F(1, 324)
    for n in range(6):
        assert after[n].total() == 324 * n
        bill = V["D"]["margins"](reference + after[n])[1]
        for u in A:
            for b in A:
                assert bill[b, u] == baseline[b, u] * (1 + n * (b == 0))
    assert len(eligible) == len(set(eligible.values())) == 228
    z = V["geometry"](offline)
    assert z["dist"] == [F(11, 19)] * 3 + [F(110, 171)] * 3
    assert z["volume2"] == F(565675, 180007596)
    for c in L:
        inside = D["roles"](c)
        counts = Counter(TEST["project"](r, inside) for r in eligible.values())
        before = Counter(TEST["project"](obs[k][3], inside) for k in trials)
        for s in S:
            if D["gate"](c, s):
                for j in (0, 3):
                    x = TEST["project"](eligible[c, s, 3, j], inside)
                    assert counts[x] == before[x]
    print("All five inquiry costs included. Equal work per buyer. Passive stock: 228.")


def check():
    raw = gzip.decompress(TEST["OUT"].read_bytes())
    old = gzip.decompress(D["OUT"].read_bytes())
    assert (
        sha256(raw).hexdigest() == TEST["DIGEST"]
        and sha256(old).hexdigest() == D["DIGEST"]
    )
    obs = D["inspect"](old)
    data, late = records(obs, TEST["inspect"](raw, obs))
    costs(raw, obs)
    unresolved(data, late)
    check_decoder(data, late)
    compare(data)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Use assertions and no arguments.")
    check()
