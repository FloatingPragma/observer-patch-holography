"""Measure a continuing entropy rate by a local count of missing order bits."""

from collections import Counter, defaultdict
from dataclasses import replace
from fractions import Fraction as F
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
TEST = run_path(str(HERE / "openness.py"))
D = TEST["D"]
A, L, S, P, M, R = (D[x] for x in ("A", "L", "S", "P", "M", "R"))
OUT = HERE / "rounds.json.gz"
DIGEST = "a9f856cecc4ba92bb122dded309bd017d8cf56ae4f64267faae2c5049341e904"
OPTIONS = [(c, j) for c in L for j in (0, 3)]
X = (0, 0, 0, 0)
Y = (0, 2, 2, 2)


def program(c, j):
    return D["window"](c, 3, j) + (0,) * 4


def acquire():
    base = run_path(str(HERE / "acquire.py"))["BANK"]["BASE"]
    engine = base["LAB"]
    a = base["make_opening"](2026, True, P).a
    rows = []
    for s in S:
        h = a.hand.copy()
        h[A] = s
        mask = a.mask.copy()
        mask[33] = 1
        origin = engine["Settlement"](replace(a, hand=h, mask=mask)).advance()
        assert origin.settled and not origin.credit.any() and not origin.debit.any()
        seq = program(33, 0) + sum((program(c, j) for c, j in OPTIONS), ())
        bank = engine["reserve"](origin, Counter(seq))
        for k, u in enumerate(seq, 1):
            start = int(bank.debit[u] + bank.credit[u])
            engine["advance_reserved"](bank, {u: 1})
            assert bank.settled and bank.funding_log[u, start] == (1,)
            assert bank.stock[P["sink"]] == k and all(bank.stock[v] == 1 for v in A)
        assert not bank.remaining and len(bank.funding_log) == len(seq)
        rows.append([bank.words(v).tobytes().hex() for v in A])
    return json.dumps(rows, separators=(",", ":")).encode()


def segment(books):
    # Every third receipt plus its issue at a leaf. Every ninth issue at 0.
    pieces = []
    for u, raw in zip(A, books, strict=True):
        words = bytes.fromhex(raw)
        ends = [k + 1 for k, z in enumerate(words) if (z % 8 >= 3 if u else z % 8 < 3)]
        stops = [0] + ([i + 1 for i in ends[2::3]] if u else ends[8::9])
        assert stops[-1] == len(words) and len(stops) == 8
        pieces.append(
            [words[i:j].hex() for i, j in zip(stops[:-1], stops[1:], strict=True)]
        )
    return list(zip(*pieces, strict=True))


def inspect(raw):
    old = gzip.decompress(TEST["OUT"].read_bytes())
    assert sha256(old).hexdigest() == TEST["DIGEST"]
    prior = {
        k: tuple(z[4]) for k, z in zip(TEST["starts"](), json.loads(old), strict=True)
    }
    rows = {}
    paths = {}
    for s, books in zip(S, json.loads(raw), strict=True):
        first, *rest = segment(books)
        assert first == prior[33, s, 3, 0]
        for t, row in zip(OPTIONS, rest, strict=True):
            c, j = t
            # Same signed doors as the first marked pass, now all labels present.
            expected = tuple(
                bytes(v | 8 for v in bytes.fromhex(word)).hex()
                for word in prior[c, s, 3, j]
            )
            assert row == expected
            rec = []
            for u, word, start in zip(A, row, s, strict=True):
                events = bytes.fromhex(word)
                rec.append(TEST["ticks"](word))
                sent = [v % 8 for v in events if v % 8 < 3]
                assert sent == [
                    (start + k) % 3 for k in range(9 if u == 0 else 6 if u == c else 3)
                ]
            assert rec == [4, 3, 3, 3]
            # Reconstruct the ordered paths and check the full signed list.
            state = s
            ordered = []
            recovered = {u: [] for u in A}
            for b in program(*t):
                path = R[state, b][0]
                ordered.append(path)
                last = None
                for u, k in path:
                    if last is not None:
                        recovered[u].append(11 + P["incoming"][str(u)].index(last))
                    recovered[u].append(8 + k)
                    last = u
                state = M[state][b]
            assert state == s
            assert tuple(bytes(recovered[u]).hex() for u in A) == row
            rows[s, t] = row
            paths[s, t] = ordered
    assert len(set(rows.values())) == 324
    return rows, paths


def missing(rows, inside):
    bits = {}
    for s in S:
        assert len({rows[s, t][0] for t in OPTIONS}) == 6
        groups = Counter(TEST["project"](rows[s, t], inside) for t in OPTIONS)
        assert set(groups.values()) <= {1, 2}
        for t in OPTIONS:
            bits[s, t] = groups[TEST["project"](rows[s, t], inside)] - 1
            if t[0] not in inside:
                assert bits[s, t] == 1
    assert sum(bits.values()) == 156
    sizes = []
    for n in range(1, 10):
        groups = defaultdict(set)
        for k, row in rows.items():
            hub = bytes.fromhex(row[0])
            stop = [i + 1 for i, x in enumerate(hub) if x % 8 < 3][n - 1]
            groups[hub[:stop]].add(bits[k])
        sizes.append((len(groups), sum(len(v) > 1 for v in groups.values())))
    assert sizes[-3:] == [(315, 4), (321, 0), (321, 0)]
    return bits


def compare(rows, paths):
    bits = {u: missing(rows, D["roles"](u)) for u in L}[65]
    assert sum(r[0].startswith("0d") for r in rows.values()) == 54
    totals = Counter(p for seq in paths.values() for p in seq)
    assert (
        len(totals) == 51
        and len({(c, p) for (_, (c, j)), seq in paths.items() for p in seq}) == 87
    )
    V = D["V"]
    reference = D["D"]["Q"]
    tab = V["D"]["margins"](totals)[1]
    ref = V["D"]["margins"](reference)[1]
    for u in A:
        for b in A:
            assert tab[b, u] == ref[b, u] * 6 * (5 if b == 0 else 1)
    assert V["geometry"](reference)["volume2"] == F(1, 324)
    change = {(X, (33, 3)): 1, (X, (7, 3)): -1, (Y, (33, 0)): -1, (Y, (7, 0)): 1}
    for c in (33, 7):
        a = paths[X, (c, 3)]
        assert paths[Y, (c, 0)] == a[-1:] + a[:-1]
    assert [bits[k] for k in change] == [0, 1, 0, 0]
    assert sum(w * bits[k] for k, w in change.items()) == -1
    assert sum(w * rows[k][0].startswith("0d") for k, w in change.items()) == -1
    # Twenty equally weighted copies of each option per opening.
    inside = (33, 7)
    ratio = F(1)
    for s in (X, Y):
        counts = Counter(TEST["project"](rows[s, t], inside) for t in OPTIONS)
        delta = Counter()
        for (u, t), weight in change.items():
            if u == s:
                delta[TEST["project"](rows[s, t], inside)] += weight
        for key, n in counts.items():
            m = 20 * n
            ratio *= F(m**m, (m + delta[key]) ** (m + delta[key]))
    assert ratio > 1
    print(
        "54 uninterrupted runs. Four receipts at 0 and three at each leaf per eight grants."
    )
    print(
        "All 324 signed records. 156 unresolved order choices. Eight hub issues give the count."
    )
    print(
        "Both path rotations exact. 87 marked path counts fixed, one lost bit and positive entropy change."
    )


def check():
    raw = gzip.decompress(OUT.read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    if sys.argv[1:]:
        assert acquire() == raw
    compare(*inspect(raw))


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--acquire"]):
        raise SystemExit("Use assertions. Add --acquire to repeat the 54 banks.")
    check()
