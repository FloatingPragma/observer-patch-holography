"""Use the source's own return count to select comparable four-grant experiments."""

from collections import Counter
from dataclasses import replace
from fractions import Fraction as F
import gzip
from hashlib import sha256

import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "forward.py"))
V = D["V"]
P, L, A, S, M, R = (
    D["PANEL"],
    D["L"],
    D["PANEL"]["sites"],
    sorted(V["OPENINGS"]),
    D["MOVE"],
    D["ROUTES"],
)
OUT = HERE / "pulse.json.gz"
DIGEST = "1a0564758dbe337b7932103a06a6e0afba0a1f945ccb340729540eabf8be1e33"


def window(c, n, j):
    return (c,) * j + (0,) + (c,) * (n - j)


def programs(doses=(1, 2, 3, 4)):
    for c in L:
        for s in S:
            for n in doses:
                for j in range(n + 1):
                    yield c, s, n, j


def acquire(doses=(1, 2, 3, 4)):
    base = run_path(str(HERE / "acquire.py"))["BANK"]["BASE"]
    engine = base["LAB"]
    a = base["make_opening"](2026, True, P).a
    rows = []
    for c, s, n, j in programs(doses):
        h = a.hand.copy()
        h[A] = s
        mask = a.mask.copy()
        mask[c] = 1
        origin = engine["Settlement"](replace(a, hand=h, mask=mask)).advance()
        assert origin.settled and not origin.credit.any() and not origin.debit.any()
        seq = window(c, n, j)
        bank = engine["reserve"](origin, Counter(seq))
        for k, u in enumerate(seq, 1):
            start = int(bank.debit[u] + bank.credit[u])
            engine["advance_reserved"](bank, {u: 1})
            assert bank.settled and bank.funding_log[u, start] == (1,)
            assert bank.stock[P["sink"]] == k and all(bank.stock[v] == 1 for v in A)
        assert not bank.remaining and len(bank.funding_log) == n + 1
        rows.append([bank.words(u).tobytes().hex() for u in A])
    return json.dumps(rows, separators=(",", ":")).encode()


def roles(c):
    return L[(L.index(c) + 1) % 3], L[(L.index(c) + 2) % 3]


def gate(c, s):
    a, b = roles(c)
    target = {u: P["doors"][str(u)][k] for u, k in zip(A, s, strict=True)}
    return target[0] == a and target[a] == target[b] == P["sink"]


def plain(p):
    return tuple((u, k) for u, k, tag in p)


def read(row, c):
    # Recover roots by signed entries and route every original by link ordinal.
    # No grant boundaries or information about the order of buyers.
    packets = {}
    incoming, outgoing = Counter(), Counter()
    paid = {}
    roots = []
    ticks = {}
    for u, raw in zip(A, row, strict=True):
        known = int(u == c)
        credit = []
        pending = None
        for val in bytes.fromhex(raw):
            tag, pos = divmod(val, 8)
            if pos >= 3:
                assert pos <= 5 and pending is None
                source = P["incoming"][str(u)][pos - 3]
                incoming[source, u] += 1
                pending = (source, u, incoming[source, u])
                packets[pending] = tag
                known |= tag
                credit.append(tag)
                continue
            assert tag == known
            if pending is None:
                pending = (u, len(roots))
                roots.append(pending)
            dest = P["doors"][str(u)][pos]
            outgoing[u, dest] += 1
            nxt = None if dest == P["sink"] else (u, dest, outgoing[u, dest])
            paid[pending] = ((u, pos, tag), nxt)
            pending = None
        ticks[u] = tuple(credit)
        assert pending is None
    hist = Counter()
    for key in roots:
        path = []
        while key is not None:
            record, key = paid.pop(key)
            if key is not None:
                assert packets.pop(key) == record[2]
            path.append(record)
        hist[tuple(path)] += 1
    assert not paid and not packets
    return hist, ticks


def inspect(raw, doses=(1, 2, 3, 4)):
    observed = {}
    for (c, s, n, j), row in zip(programs(doses), json.loads(raw), strict=True):
        h, ticks = read(row, c)
        direct = Counter(plain(p) for p in h.elements())
        forecast = Counter()
        opening = s
        for u in window(c, n, j):
            forecast[R[opening, u][0]] += 1
            opening = M[opening][u]
        assert direct == forecast
        observed[c, s, n, j] = (direct, h, ticks, tuple(row), opening)
    return observed


def classify(obs):
    for c in L:
        a, b = roles(c)
        for n, total, changes in ((1, 20, 4), (2, 12, 8), (3, 8, 8), (4, 4, 4)):
            marks = Counter()
            for s in S:
                data = [obs[c, s, n, j] for j in range(n + 1)]
                start = data[0]
                pulse = data[-1]
                assert len({tuple(len(v[2][u]) for u in A) for v in data}) == 1
                assert len({v[4] for v in data}) == 1
                quiet = not start[2][c]
                delta = D["difference"](pulse[0], start[0])
                stable = delta[:3] == (0, 0, 0)
                if n <= 3:
                    assert stable == quiet
                if not quiet:
                    marks["return but stable"] += int(stable)
                    continue
                marks["accepted"] += 1
                marks["active"] += int(delta[3] == 1)
                assert stable and delta[3] in (0, 1)
                assert (delta[3] == 0) == (pulse[0] == start[0])
                for v in data:
                    assert D["difference"](v[0], start[0])[:3] == (0, 0, 0)
                if n == 3:
                    assert gate(c, s)
                    turns = P["doors"][str(c)]
                    ordinal = 1 + (turns.index(0) - s[A.index(c)]) % 3
                    assert ordinal in (1, 2)
                    marks[ordinal] += 1
                    for j, (h, t, ticks, row, _) in enumerate(data):
                        forward = int(j >= ordinal)
                        assert ticks == {c: (), 0: (1,), a: (forward,), b: (1,)}
                        assert D["totals"](h)[:4] == (7, 3, 1, forward)
                        assert (h, t, row) == (
                            data[3 * forward][0],
                            data[3 * forward][1],
                            data[3 * forward][3],
                        )
            assert marks["accepted"] == total and marks["active"] == changes
            assert marks["return but stable"] == 7 * int(n == 4)
            if n == 3:
                assert sum(gate(c, s) for s in S) == 8
                assert marks[1] == marks[2] == 4
    print("Per source for 1..4 grants: accepted 20,12,8,4. Active 4,8,8,4.")
    print(
        "All three-grant trials: clock, first source receipt and grant position agree."
    )


def labels(c, record):
    direct, h, ticks, books, _ = record
    return [
        direct.copy(),
        h.copy(),
        Counter({(c, p): n for p, n in h.items()}),
        Counter({books: 1}),
    ]


def compare(obs):
    q = Counter({p: 3 * n for p, n in D["Q"].items()})
    star = V["geometry"](q)
    mixed = [Counter() for _ in range(4)]
    reference = [Counter() for _ in range(4)]
    changes = []
    for j in (0, 3):
        blind = Counter()
        active = Counter()
        for c in L:
            for s in S:
                before = obs[c, s, 3, j]
                after = obs[c, s, 3, 3 - j if gate(c, s) else j]
                blind.update(before[0])
                active.update(after[0])
                for x, y in zip(reference, labels(c, before), strict=True):
                    x.update(y)
                for x, y in zip(
                    mixed, labels(c, after if j == 0 else before), strict=True
                ):
                    x.update(y)
                if gate(c, s) and not j:
                    step = labels(c, after)
                    for x, y in zip(step, labels(c, before), strict=True):
                        x.subtract(y)
                    changes.append(step)
        assert blind == q
        g = V["geometry"](active)
        sign = 1 if not j else -1
        assert D["difference"](active, q)[:6] == (0, 0, 0, 24 * sign, 0, 48 * sign)
        assert g["dist"] == star["dist"] and g["volume2"] == F(1, 324)
        assert g["loops"] == [F(8 * sign, 243)] * 3
    # Both directions enter at the reference. Mixed replaces only the
    # earlier copy at each of the 24 eligible starts.
    for index, (base, changed, power, n) in enumerate(
        zip(reference, mixed, (1, 2, 1, 0), (51, 99, 141, 276), strict=True)
    ):
        assert len(base) == n and sum(base.values()) == (324 if index == 3 else 1296)
        rebuilt = base.copy()
        for step in changes:
            v = step[index]
            rebuilt.update(v)
            assert sum(v.values()) == 0 and set(v) <= set(base)
            if index == 3:
                assert all(base[p] == 1 for p in v if v[p])
            product_ratio = F(1)
            for p, a in v.items():
                product_ratio *= F(base[p]) ** a
            assert product_ratio == F(3, 2) ** power
        assert rebuilt == changed
        moved = Counter((n, changed[p] - n) for p, n in base.items() if changed[p] != n)
        print(len(base), "outcomes. Changed bin counts", dict(moved))
    assert Counter(reference[3].values()) == {1: 228, 2: 48}
    print(
        "Both unselected orders give 51 balanced path counts. Each selected reversal moves 24 turns at fixed volume."
    )


def check():
    raw = gzip.decompress(OUT.read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    if sys.argv[1:]:
        assert acquire() == raw
    obs = inspect(raw)
    assert len(obs) == 2268
    classify(obs)
    compare(obs)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--acquire"]):
        raise SystemExit("Use assertions. Add --acquire to repeat the acquisitions.")
    check()
