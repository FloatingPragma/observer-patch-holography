"""A phase change and a duration test on the same payments."""

from collections import Counter
from fractions import Fraction
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAW = next(p for p in HERE.parents if p.name == "level_indexed_repair")
A = run_path(str(HERE / "advance.py"))
S = run_path(
    str(LAW / "openRSI/switch/transit/intake/dial/radar/inquiry/arrival/read.py")
)
D = S["D"]
R = A["R"]
IDS = R["IDS"]


def read(path, digest):
    raw = decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def six():
    for order, n, h, _, words in read(
        LAW / "openRSI/relay_work/spans.json.gz",
        "715d50bb3dbef4fab939534f05ced11b2773e15c67a2ce220f37c8c7cbeb8334",
    ):
        b = list(map(bytes.fromhex, words))
        std = D["P"]["slots"](True)[23]
        t = bytes.maketrans(bytes(range(3, 6)), bytes(3 + std.index(v) for v in order))
        pp = [*b]
        pp[4] = pp[4].translate(t)
        p = D["routes"](True, pp)
        yield order, n, h, b, p


def clock(book):
    t = [0]
    for a, b in zip(book, book[1:]):
        if a < 3:
            step = (7 if a == 0 else 1) if b < 3 else b + (10, 3, 2)[a]
        else:
            step = 6 - a + (b + 2) % 3 if b < 3 else b - a
        assert step > 0
        t.append(t[-1] + step)
    return t


def reach(first, last, p, t):
    # Latest entry at first in each event's causal past.
    seen = [[] for _ in p]
    inputs = [{i: (v, j) for i, v, j in row} for row in p]
    for u in range(8):
        if u == first:
            seen[u] = list(range(len(t[first])))

    # Each path from one relay to the other runs through the six-site ring.
    def prior(u, i):
        if i < 0:
            return -1
        while len(seen[u]) <= i:
            k = len(seen[u])
            q = seen[u][-1] if k else -1
            if k in inputs[u]:
                q = max(q, prior(*inputs[u][k]))
            seen[u].append(q)
        return seen[u][i]

    return max(
        t[first][i] - value
        for j, value in enumerate(t[last])
        if (i := prior(last, j)) >= 0
    )


def match(b, p):
    for A, B in [(7, 4), (4, 7), (0, 1), (1, 0)]:
        q = [(i, j) for i, w, j in p[A] if w == B]
        for (i, j), (k, h) in zip(q, q[1:]):
            yield b[A][i : k + 1], b[B][j : h + 1]


def check_dates(b, p, rank):
    t = {u: clock(b[u]) for u in (0, 1, 4, 7)}
    for f, relay, total in ((0, 1, 1), (7, 4, 9 + rank)):
        send = {t[relay][i] - t[f][j] for i, w, j in p[relay] if w == f}
        back = {t[f][i] - t[relay][j] for i, w, j in p[f] if w == relay}
        assert len(send) == len(back) == 1 and sum(send) + sum(back) == total
        assert all(w == relay for _, w, _ in p[f])
        assert all(w != f for u, row in enumerate(p) if u != relay for _, w, _ in row)
        if f == 7:
            # Same issue dates. Move receipts earlier by the priority rank.
            alt = [v - rank * (x >= 3) for v, x in zip(t[f], b[f], strict=True)]
            assert all(x < y for x, y in zip(alt, alt[1:]))
            assert {alt[i] - t[relay][j] + sum(send) for i, w, j in p[f]} == {9}
    assert reach(1, 4, p, t) + reach(4, 1, p, t) < 0


def vector(w):
    z = [0] * 36
    for a, b in zip(w, w[1:]):
        z[6 * a + b] += 1
    return z


def reduce(row, basis):
    for i, base in sorted(basis.items()):
        if row[i]:
            row = [x - row[i] * y for x, y in zip(row, base, strict=True)]
    return row


def system(pairs):
    basis = {}
    for x, y in sorted(pairs):
        z = reduce([a - b for a, b in zip(vector(x), vector(y), strict=True)], basis)
        if any(z):
            i = next(i for i, x in enumerate(z) if x)
            basis[i] = [Fraction(v, z[i]) for v in z]
    return basis


def implies(basis, test):
    word, factor = test
    turn = vector(bytes([0, 1, 2, 0]))
    return not any(
        reduce([a - factor * b for a, b in zip(vector(word), turn, strict=True)], basis)
    )


def phase():
    seen = Counter()
    pairs = set()
    groups = {}
    for path, digest in ((R["OUT"], R["SHA"]), (A["OUT"], A["SHA"])):
        for pr, pair, h, first, src, rule, m, _, words, front, _ in read(path, digest):
            if rule not in ("A", "D"):
                continue
            b = list(map(bytes.fromhex, words))
            p = D["routes"](pr, b)
            assert R["C"]["reports"](pr, b) == front
            check_dates(b, p, 0 if pr else 2)
            pairs.update(match(b, p))
            seen[rule] += 1
            if rule != "D":
                continue
            relay = IDS.index(R["D"]["outside"](tuple(pair))[2])
            f = 7 if relay == 4 else 0
            incoming = [(i, j) for i, u, j in p[relay] if u == f]
            # Intake with three consecutive receipts.
            triples = {
                i + k
                for i in range(len(b[relay]) - 2)
                if min(b[relay][i : i + 3]) >= 3
                for k in range(3)
            }
            n = (
                next(
                    j
                    for j, (pos, _) in enumerate(incoming, 1)
                    if j >= 25 and pos in triples
                )
                + 7
                + 4 * ((m - 23) // 3)
            )
            lo, mid, end, after = incoming[n - 2 : n + 2]
            i, j = (mid[0], end[0]) if pr else (lo[0], mid[0])
            if relay == 4 and pair.index(src) == 1:
                pos, _, u = next((t, v, w) for t, v, w in p[f] if w > mid[0])
                assert b[f][mid[1] : pos + 1] == bytes((2, 0, 3))
                assert b[relay][mid[0] : u + 1] == (
                    bytes((3, 5, 2, 0)) if pr else bytes((5, 2, 0))
                )
            pref = b[f][: after[1] + 1]
            reports = front[int(f == 0)][: pref.count(3)]
            groups.setdefault((pr, tuple(h), first, m, relay), {})[pair.index(src)] = (
                pref,
                reports,
                b[relay][i : j + 1],
                b[relay][end[0] : after[0] + 1],
            )
    assert seen == {"A": 80, "D": 80} and len(groups) == 40

    def inserts(long, short):
        seq = iter(long)
        return len(long) > len(short) and all(c in seq for c in short)

    for g in groups.values():
        assert g[0][:2] == g[1][:2]
        assert inserts(g[0][2], g[1][2]) and inserts(g[1][3], g[0][3])
    print("40 pairs. Opposite insertions with identical sponsor prefixes.")
    assert len(pairs) == 130
    return system(pairs), groups


def check():
    basis, groups = phase()
    assert len(basis) == 18
    unique = set()
    tests = set()
    own = Counter()
    for order, n, h, b, p in six():
        unique.add((tuple(order), n, h))
        check_dates(b, p, order.index(40))
        assert [(i + 1, j + 1) for i, u, j in p[3] if u == 4][1:4] == [
            (2, 12),
            (6, 19),
            (8, 24),
        ]
        target = ((b[4][11:19], 3), (b[4][18:24], 3), (b[3][1:6], 2), (b[3][5:8], 1))
        tests.update(target)
        local = system(set(match(b, p)))
        own[all(implies(local, test) for test in target)] += 1
    assert len(unique) == 168
    for test in tests:
        assert implies(basis, test)
    assert own == {True: 152, False: 16}
    print("All 168 histories. Single history certificates", own)
    return groups


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
