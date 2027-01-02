"""Compare 33's directly counted contacts with the paid work panels."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from math import gcd, lcm, prod
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "advance.py"))
M = A["M"]
SRC = M["SRC"]
D = SRC["D"]
SITES = SRC["ALL"]
ARMS = D[33]
LEAVES = A["LEAVES"]
NAMES = ("A", "B", "C", "D", "A2", "D2", "Dp", "Dm", "Dp3", "Dm3")
PERIODS = (
    (192, 710, 35),
    (87, 611, 22),
    (141, 577, 473),
    (123, 703, 27),
    (384, 710, 175),
    (123, 703, 81),
    (123, 703, 81),
    (123, 703, 81),
    (123, 703, 81),
    (123, 703, 81),
)
DIGEST = "2d2ddc08f6d301e6d06e3862c8b3831694d04b812309240b184573c29b6f7e01"


def policy(name):
    g = A["RATES"]["ABCD".index(name[0])]
    rows = {}
    for u, t in zip(LEAVES, g, strict=True):
        p, q = t.numerator, 2 * t.denominator
        marks = [-(-p * i // q) + (-p * (i - 1) // q) for i in range(1, q + 1)]
        factor, swap = {
            ("A2", 1): (2, [3, 6]),
            ("A2", 7): (5, [13, 27, 64, 128]),
            ("D2", 7): (3, [24, 26, 48, 70]),
            ("Dp", 7): (3, [24, 25, 48, 49]),
            ("Dm", 7): (3, [22, 24, 46, 48]),
        }.get((name.rstrip("3"), u), (1, []))
        if name.endswith("3") and u == 1:
            swap = [1, 3]
        marks *= factor
        for j in swap:
            marks[j - 1] ^= 1
        assert F(2 * sum(marks), len(marks)) == t and marks[-1] == 0
        rows[u] = marks
    return rows


def acquire(names=NAMES, periods_by_name=PERIODS, choose=policy):
    base = run_path(str(HERE.parent / "acquire.py"))
    from continuation import reserve, advance_reserved

    result = []
    for priority, (w, _, _, _) in enumerate(SRC["captures"]()):

        def capture(reverse):
            a, sites = base["setup"](True, bool(priority))
            parent = base["Settlement"](a).advance(reverse=reverse)
            assert sites == SITES and parent.settled
            assert all(parent.words(u).tobytes() == w[u] for u in SITES)

            def run(name, periods):
                pattern = choose(name)
                stop = 3 * max(periods)
                child = reserve(parent, {u: 4 * stop for u in (33,) + LEAVES})
                count = Counter()
                supply = 33
                orders = []
                while True:
                    version = int(child.credit[supply] + child.debit[supply])
                    orders.append([supply, version - len(w[supply])])
                    old = child.debit.copy()
                    advance_reserved(child, [supply], reverse=reverse)
                    assert child.settled and child.funding_log[supply, version] == (1,)
                    # The final collector issue at a marked leaf admits a local unit.
                    supply = 33
                    for u, row in pattern.items():
                        if (
                            child.debit[u] > old[u]
                            and D[u][(child.hand[u] - 1) % 3] == 136
                        ):
                            if row[count[u] % len(row)]:
                                assert supply == 33
                                supply = u
                            count[u] += 1
                    if supply == 33 and child.debit[33] - parent.debit[33] >= stop:
                        break
                assert child.stock[136] == 14000000 + len(orders)
                assert all(child.stock[u] == 1 for u in SITES)
                lines = []
                for u in SITES:
                    b = child.words(u).tobytes()
                    assert b.startswith(w[u])
                    lines.append(b[len(w[u]) :].hex())
                return [orders, lines]

            return [run(*v) for v in zip(names, periods_by_name, strict=True)]

        result.append(capture(False))
        assert result[-1] == capture(True)
        print("Both traversals", priority, flush=True)
    return json.dumps(result, separators=(",", ":")).encode()


def subtree(u, parent):
    return [u] + [a for v in D[u] if v not in (parent, 136) for a in subtree(v, u)]


def read(name, periods, start, peers, raw, choose=policy, rates=None):
    orders, lines = raw
    suffix = dict(zip(SITES, map(bytes.fromhex, lines), strict=True))
    hand = start.copy()
    at = Counter()
    calls = [bytearray() for u in ARMS]
    stop = 3 * max(periods)
    pattern = choose(name)
    c = Counter()
    funds = iter(orders)
    grant_counts = Counter()
    paid = {}

    def grant(u):
        assert next(funds) == [u, at[u]]
        grant_counts[u] += 1

    def issue(u):
        door = suffix[u][at[u]]
        assert door == hand[u]
        hand[u] = (door + 1) % 3
        at[u] += 1
        v = D[u][door]
        if v != 136:
            assert suffix[v][at[v]] == 3 + peers[v].index(u)
            at[v] += 1
        return v

    assert hand[33] == 0
    fresh = True
    for k in range(stop + 3):
        if fresh:
            grant(33)
        arm = k % 3
        v = issue(33)
        assert v == ARMS[arm]
        while v != 33:
            u = v
            v = issue(u)
            if v == 136:
                if u not in pattern:
                    break
                paid_now = pattern[u][c[u] % len(pattern[u])]
                c[u] += 1
                if not paid_now:
                    break
                grant(u)
                v = u
        fresh = v != 33
        calls[arm].append(int(not fresh))
        n = len(calls[arm])
        p = periods[arm]
        if n == p:
            for u in subtree(ARMS[arm], 33):
                assert start[u] == hand[u]
            leaf = LEAVES[arm]
            assert c[leaf] > 0 and c[leaf] % len(pattern[leaf]) == 0
            assert c[leaf] % 2 == 0
            paid[leaf] = (c[leaf] // 2, grant_counts[leaf])
            assert calls[arm][-1] == 0
            # The first aligned calls begin with the old last doors.
            assert D[ARMS[arm]][(start[ARMS[arm]] - 1) % 3] != 33
        assert calls[arm][-1] == calls[arm][(n - 1) % p]
        if fresh and k + 1 >= stop:
            break
    assert fresh and k + 1 >= stop and next(funds, None) is None
    assert all(at[u] == len(w) for u, w in suffix.items())
    g = A["RATES"]["ABCD".index(name[0])] if rates is None else rates
    assert tuple(F(paid[u][1], paid[u][0]) for u in LEAVES) == g
    # Read again at the centre alone.
    h = 0
    for k in range(sum(map(len, calls))):
        i = k % 3
        assert suffix[33][h] == i
        h += 1
        bit = int(h < len(suffix[33]) and suffix[33][h] >= 3)
        if bit:
            assert peers[33][suffix[33][h] - 3] == ARMS[i]
            h += 1
        assert bit == calls[i][k // 3]
    assert h == len(suffix[33])
    print(
        name,
        "issues",
        sum(map(len, calls)),
        "offers",
        grant_counts[33],
        "leaf turns & grants",
        paid,
    )
    return tuple(bytes(word[:p]) for word, p in zip(calls, periods, strict=True))


def totals(words):
    # Once we fix a common residue the three remaining periods are coprime.
    n = tuple(map(len, words))
    full = lcm(*n)
    e = lcm(gcd(n[0], n[1]), gcd(n[1], n[2]), gcd(n[2], n[0]))
    periods = [a // gcd(a, e) for a in n]
    assert e * prod(periods) == full
    counts = Counter()
    for phase in range(e):
        for j in range(3):
            options = []
            for i, w in enumerate(words):
                size = periods[i]
                yes = sum(w[(phase - int(i > j) + k * e) % len(w)] for k in range(size))
                options.append((size - yes, yes))
            for y in range(7):
                if not y & (1 << j):
                    counts[1 << j, y] += prod(
                        line[(y >> i) & 1] for i, line in enumerate(options)
                    )
    assert sum(counts.values()) == sum(
        (len(w) - sum(w)) * (full // len(w)) for w in words
    )
    return counts


def stats(cnt):
    n = sum(cnt.values())
    H = [F(0), F(0)]
    for (j, y), k in cnt.items():
        assert k > 0
        d = sum(x for (_, z), x in cnt.items() if z == y)
        for i, v in enumerate(A["WORK"]["log_bounds"](F(d, k))):
            H[i] += F(k, n) * v
    return tuple(H)


def results(name, words):
    idx = "ABCD".index(name[0])
    r = tuple(F(sum(w), len(w)) for w in words)
    ref = M["law"](r)
    cnt = totals(words)
    N = sum(cnt.values())
    P = {pair: F(n, N) for pair, n in cnt.items()}
    hit = P == ref
    assert hit == (name in ("A2", "B", "C", "D2"))
    q, v = M["geom"](M["odds"](r))[1:]
    assert (q, v) == (A["Q"][idx], A["V"][idx])
    s1, s37, s7 = (1 / (3 - x) for x in A["RATES"][idx])
    assert r == (
        1 / (3 - 1 / (F(8, 3) - 1 / (3 - s1))),
        1 / (3 - F(144, 329) - s37),
        1 / (3 - s7),
    )
    if hit:
        assert contacts(P) == SRC["volumes"](r)
    qc = sum(
        n * (3 if y.bit_count() == 2 else y.bit_count()) for (_, y), n in P.items()
    )
    vc = sum(n for (_, y), n in P.items() if y.bit_count() == 2)
    h = stats(cnt)
    print(name, N, hit, "Q,V error", qc - q, vc - v)
    A["WORK"]["show"]("Entropy", h)
    print("counts", [cnt[t] for t in sorted(cnt)])
    return cnt


def contacts(P):
    return tuple(
        sum(v for (j, y), v in P.items() if (j | y) & m == m)
        for m in (1, 2, 4, 3, 5, 6, 7)
    )


def discriminant(P):
    a, b, c, d, e, f, g = contacts(P)
    h, i, k = a * b - d, a * c - e, b * c - f
    term = g - a * b * c + a * k + b * i + c * h
    return term**2 - 4 * h * i * k


def compare(counts):
    base = counts["D2"]
    n = sum(base.values())
    assert n == 3876195
    for plus, minus, expected in [
        ("Dp", "Dm", (2244, -5191, 2947)),
        ("Dp3", "Dm3", (2244, -4488, 2244)),
    ]:
        p, m = counts[plus], counts[minus]
        assert p + m == base + base and sum(p.values()) == sum(m.values()) == n
        assert (
            tuple(
                sum(p[j, y] - base[j, y] for j, y in base if y.bit_count() == i)
                for i in range(3)
            )
            == expected
        )
    reference = {k: F(t, n) for k, t in base.items()}

    def blend(x, y):
        return {k: F(2244 * counts[x][k] + 2947 * counts[y][k], 5191 * n) for k in base}

    pos, neg = blend("Dp", "Dm3"), blend("Dm", "Dp3")
    assert all(pos[k] + neg[k] == 2 * t for k, t in reference.items())
    delta = {k: pos[k] - t for k, t in reference.items()}
    shift = F(525844, 6707109415)
    assert contacts(delta)[-1] == 0
    assert sum(contacts(delta)[3:6]) == sum(contacts(delta)[:3]) == shift
    assert all(sum(v for (j, y), v in delta.items() if j == i) == 0 for i in (1, 2, 4))
    A["WORK"]["show"](
        "Slope magnitude", tuple(shift * t for t in A["WORK"]["log_bounds"](F(3, 2)))
    )
    hm, h0, hp = map(stats, (neg, reference, pos))
    assert hm[0] > h0[1] and h0[0] > hp[1]
    for name, t in zip(("negative", "zero", "positive"), (hm, h0, hp), strict=True):
        A["WORK"]["show"](name, t)
    # On the whole segment all inferred squared moduli stay positive.
    for P in (pos, neg):
        assert sum(P.values()) == 1 and min(P.values()) > 0
    a, b, c, d, e, f, _ = contacts(reference)
    da, db, dc, dd, de, df, _ = contacts(delta)
    for x, dx, y, dy, z, dz in (
        (a, da, b, db, d, dd),
        (a, da, c, dc, e, de),
        (b, db, c, dc, f, df),
    ):
        assert (x - abs(dx)) * (y - abs(dy)) > z + abs(dz)

    def evaluate(t):
        return discriminant({k: p + t * delta[k] for k, p in reference.items()})

    coeff = [
        r[0]
        for r in A["WORK"]["solve"](
            [[t**j for j in range(7)] + [evaluate(t)] for t in range(-3, 4)], 7
        )
    ]
    assert coeff[0] == 0 and -coeff[1] - sum(map(abs, coeff[2:])) > F(48, 10**8)
    for key in ("Dp", "Dp3", "Dm", "Dm3"):
        assert (1 if key.startswith("Dp") else -1) * discriminant(
            {k: F(v, n) for k, v in counts[key].items()}
        ) > 0


def check(repeat=False):
    raw = decompress((HERE / "calls.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    if repeat:
        assert acquire() == raw
    both = []
    for (books, peers, first, _), rows in zip(
        SRC["captures"](), json.loads(raw), strict=True
    ):
        start = {
            u: (first[u] + sum(w.count(i) for i in range(3))) % 3
            for u, w in books.items()
        }
        both.append(
            [
                read(name, p, start, peers, row)
                for name, p, row in zip(NAMES, PERIODS, rows, strict=True)
            ]
        )
    assert len(both) == 2 and both[0] == both[1]
    compare(
        {name: results(name, words) for name, words in zip(NAMES, both[0], strict=True)}
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check("--acquire" in sys.argv)
