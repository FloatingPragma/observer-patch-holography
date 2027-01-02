"""Predict and check signed currents on separate 33, 96 and 0 launches."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "calls.py"))
D, SITES, ARMS = C["D"], C["SITES"], C["ARMS"]
SOURCES = (33, 96, 0)
N = 48
DIGEST = "766e5eb87248bc6951285107833ad7fea85d7bf65dcb2923d492bacb24efefaf"


def acquire():
    base = run_path(str(C["HERE"].parent / "acquire.py"))
    from continuation import reserve, advance_reserved

    result = []
    for priority, (w, _, _, _) in enumerate(C["SRC"]["captures"]()):

        def capture(reverse):
            a, sites = base["setup"](True, bool(priority))
            parent = base["Settlement"](a).advance(reverse=reverse)
            assert sites == SITES and parent.settled
            assert all(parent.words(u).tobytes() == w[u] for u in SITES)

            def run(name, source):
                pattern = C["policy"](name)
                child = reserve(parent, {u: 16 * N for u in (source,) + C["LEAVES"]})
                count = Counter()
                grants, cuts = [], []
                supply = source
                while len(cuts) < N:
                    version = int(child.credit[supply] + child.debit[supply])
                    grants.append([supply, version - len(w[supply])])
                    old = child.debit.copy()
                    advance_reserved(child, [supply], reverse=reverse)
                    assert child.settled and child.funding_log[supply, version] == (1,)
                    supply = source
                    for u, row in pattern.items():
                        if (
                            child.debit[u] > old[u]
                            and D[u][(child.hand[u] - 1) % 3] == 136
                        ):
                            if row[count[u] % len(row)]:
                                assert supply == source
                                supply = u
                            count[u] += 1
                    if supply == source:
                        cuts.append(
                            int(child.credit[33] + child.debit[33]) - len(w[33])
                        )
                assert child.stock[136] == 14000000 + len(grants)
                assert all(child.stock[u] == 1 for u in SITES)
                lines = []
                for u in SITES:
                    b = child.words(u).tobytes()
                    assert b.startswith(w[u])
                    lines.append(b[len(w[u]) :].hex())
                return [grants, cuts, lines]

            return [[run(name, s) for s in SOURCES] for name in C["NAMES"]]

        result.append(capture(False))
        assert result[-1] == capture(True)
        print("Both traversals", priority, flush=True)
    return json.dumps(result, separators=(",", ":")).encode()


def predict(words, source, peers):
    """The 33 book and local cut per trial, using just the prior response words."""
    seen = Counter()
    h = 0
    line, cuts = bytearray(), []
    for _ in range(N):
        u = source
        while True:
            if u != 33:
                w = words[ARMS.index(u)]
                reply = w[seen[u] % len(w)]
                seen[u] += 1
                if not reply:
                    break
                line.append(3 + peers[33].index(u))
            line.append(h)
            u = ARMS[h]
            h = (h + 1) % 3
        cuts.append(len(line))
    return bytes(line), cuts


def audit(name, source, raw, start, peers):
    """Verify every funding receipt and worker entry before reading 33 alone."""
    orders, cuts, lines = raw
    suffix = dict(zip(SITES, map(bytes.fromhex, lines), strict=True))
    funds = iter(orders)
    hand, at, count = start.copy(), Counter(), Counter()
    pattern = C["policy"](name)
    assert len(cuts) == N
    for cut in cuts:
        u = source
        while True:
            assert next(funds) == [u, at[u]]
            while True:
                door = suffix[u][at[u]]
                assert door == hand[u]
                hand[u] = (door + 1) % 3
                at[u] += 1
                v = D[u][door]
                if v == 136:
                    break
                assert suffix[v][at[v]] == 3 + peers[v].index(u)
                at[v] += 1
                u = v
            if u not in pattern:
                break
            row = pattern[u]
            replace = row[count[u] % len(row)]
            count[u] += 1
            if not replace:
                break
        assert cut == at[33]
    assert next(funds, None) is None
    assert all(at[u] == len(w) for u, w in suffix.items())
    return suffix[33], cuts


def currents(line, cuts, peers):
    for k in cuts:
        w = line[:k]
        yield {
            u: w.count(i) - w.count(3 + peers[33].index(u)) for i, u in enumerate(ARMS)
        }


def contrasts(a, b, c):
    for h, p, q in zip(a, b, c, strict=True):
        yield h[0] - p[0], h[96] - q[96], p[0] - q[0] + q[96] - p[96]


def span(nums):
    v = list(nums)
    return max(v) - min(v)


def limits(words):
    r = [F(sum(w), len(w)) for w in words]
    q = [1 - t for t in r]
    S = sum(q)
    assert all(0 < t < 1 for t in r)
    G = [
        [int(i == j) * r[i] + x * y / S for j, y in enumerate(q)]
        for i, x in enumerate(q)
    ]
    # Extreme residuals over the three hand phases and prefix discrepancy box.
    box = []
    for w, t in zip(words, r, strict=True):
        seq = [sum(w[:k]) - t * k for k in range(len(w))]
        box.append((min(seq), max(seq)))
    residuals = []
    for d in product(*box):
        for b in range(3):
            v = (sum(d) - sum(q[:b])) / S
            residuals.append([t * (v + int(i < b)) - d[i] for i, t in enumerate(q)])
    errors = (
        span(e[2] for e in residuals),
        span(e[0] for e in residuals),
        span(e[2] - e[0] for e in residuals),
    )
    assert max(errors[:2]) < F(5, 2) and errors[2] < F(15, 4)
    return G, errors


def verify(name, readings, words):
    G, errors = limits(words)
    (b, x, z), (_, a, y), (_, _, c) = G
    L = b + c - 2 * z
    other = 2 * x * y / a - z
    assert z > F(4, 25) and other < -F(1, 20)
    assert L < F(92, 100) and b + c - 2 * other > F(117, 100)
    for n, row in enumerate(readings, 1):
        assert min(row[:2]) >= 0
        for m, limit, err in zip(row, (z, z, L), errors, strict=True):
            assert abs(m - n * limit) <= err
    assert [r[:2] for r in readings[:4]] == [(0, 1), (0, 0), (1, 0), (1, 1)]
    p, q, u = readings[-1]
    assert min(p, q) >= 8 and u <= 44
    print(name, z, L, readings[3], readings[20], readings[22], readings[-1])
    return G


def check(repeat=False):
    old = decompress((C["HERE"] / "calls.gz").read_bytes())
    assert sha256(old).hexdigest() == C["DIGEST"]
    raw = decompress((HERE / "cross.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    if repeat:
        assert acquire() == raw
    both = []
    for (books, peers, first, _), rows, new in zip(
        C["SRC"]["captures"](), json.loads(old), json.loads(raw), strict=True
    ):
        start = {
            u: (first[u] + sum(w.count(i) for i in range(3))) % 3
            for u, w in books.items()
        }
        readings, matrices = {}, {}
        for name, p, row, runs in zip(C["NAMES"], C["PERIODS"], rows, new, strict=True):
            words = C["read"](name, p, start, peers, row)
            three = []
            for source, trial in zip(SOURCES, runs, strict=True):
                forecast = predict(words, source, peers)
                observed = audit(name, source, trial, start, peers)
                assert observed == forecast
                three.append(currents(*observed, peers))
            readings[name] = list(contrasts(*three))
            matrices[name] = verify(name, readings[name], words)
        both.append((readings, matrices))
    assert len(both) == 2 and both[0] == both[1]
    assert [readings[m][20][2] for m in ("D", "Dm", "Dm3")] == [18] * 3
    assert [readings[m][20][2] for m in ("D2", "Dp", "Dp3")] == [19] * 3
    assert [readings[m][22][0] for m in ("Dp", "Dm", "Dp3", "Dm3")] == [4, 4, 5, 5]
    # Check the held contrast of DIRECT from primary grants and branch rates.
    assert readings["D2"][-1] == (10, 9, 42)
    G = matrices["D2"]
    assert G[0][2] == F(49210, 258413)
    assert G[0][0] + G[2][2] - 2 * G[0][2] == F(1132804, 1292065)
    assert F(42, 48) + F(15, 4 * 48) == F(61, 64)
    # Only now compare with all four paid work matrices from HULL.
    work = run_path(str(C["HERE"] / "hull.py"))["read"]()
    for name, G in matrices.items():
        assert G == work["ABCD".index(name[0])]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--acquire"]):
        raise SystemExit("Enable assertions. Use --acquire for native comparison.")
    check("--acquire" in sys.argv)
