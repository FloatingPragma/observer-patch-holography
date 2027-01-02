"""Compare the split bill with the phase and time it on the same launch books."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import pairwise
from json import loads
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parents[1]
W = run_path(str(HERE / "check.py"))
M = run_path(str(HERE.parent / "midpoint.py"))
L = run_path(str(HERE.parent / "loop_dates" / "read.py"))
J, SALE = W["LOOPS"], W["SALE"]
U, P, S, C, D, _, _ = M["HIGH"]


def purchases():
    SALE["verify"]()
    out = {}
    for level, rev, priority, plan, trials, words in SALE["read"](
        SALE["FILE"], SALE["DIGEST"]
    ):
        if level != 202 or priority == 2:
            continue
        chart, roles = SALE["layout"](level, priority)
        pages = {v: bytes.fromhex(w) for v, w in zip(roles, words, strict=True)}
        grants = []
        for k, pos, sale, _ in trials:
            cuts = {v: pages[v][:n] for v, n in zip(roles, pos, strict=True)}
            assert cuts[U][-1] >= 3 and pages[U][len(cuts[U])] < 3
            assert cuts[U].count(3 + chart[U][1].index(P)) == k
            assert len(cuts[U]) - SALE["issues"](cuts[U]) == 3 * k - 1
            paid, _, _ = SALE["check_sale"](chart, roles, cuts, sale)
            assert paid[C] + paid[D] == paid.total()
            assert max(paid[C], paid[D]) <= 1
            grants.append((paid[C], paid[D]))
        assert len(grants) == 5 and (level, rev, priority, plan) not in out
        out[level, rev, priority, plan] = pages, grants
    return out


def payers(chart, books, refs, apparatus):
    for v, offset in ((P, 14), (S, 15)):
        slot = chart[v][0].index(U)
        n = 0
        for i, op in enumerate(books[v]):
            if op % 8 != slot:
                continue
            n += 1
            if 5 <= n <= 22:
                prefix = books[v][:i+1]
                assert sum(x % 8 >= 3 for x in prefix) == offset + 3 * (n - 5)
            if n == 22:
                assert refs.setdefault((apparatus, v), prefix) == prefix
                break
        assert n == 22


def times(chart, books, g):
    marks, edges = M["contacts"](chart, books, M["HIGH"], 44)
    assert M["witness"](edges)
    for k in range(1, 23):
        p, s = marks["P", k], marks["S", k]
        assert (p, s) == (2 * k - 1, 2 * k)
        assert M["follow"](edges, "USU", p) == s
        if k < 22:
            assert M["follow"](edges, "UPU", s) == marks["P", k+1]
    # Choose the first successful route from these seven books alone.
    first = None
    for k in range(1, 6):
        c = edges.get(("U", marks["P", k], "C"))
        if c is not None and edges.get(("C", c, "U")) == marks["S", k]:
            first = k
            break
    if first is not None:
        assert 2 <= first <= 5
        M["certify"](marks, edges, first, 14, 22)
    assert (first is not None) == bool(g)
    assert M["witness"](edges, shift=True) == (g == 0)
    return marks, edges


def audit():
    M["algebra"]()
    bills = purchases()
    originals = J["T"]["archive"](2) | J["T"]["archive"](3)
    data = decompress(J["FILE"].read_bytes())
    assert sha256(data).hexdigest() == J["DIGEST"]
    refs, paired = {}, {}
    histogram, bad_phase, bad_linear = Counter(), Counter(), Counter()
    phase = {(1, 1): 1, (-1, -1): 1, (1, 0): 1,
             (0, 1): 1j, (-1, 0): -1, (0, -1): -1j}
    for level, rev, flip, plan, extra in loads(data):
        if level != 202:
            continue
        key = level, rev, flip, plan
        old = originals[key][2]
        assert not old.keys() & extra.keys()
        books = {int(u): bytes.fromhex(w) for u, w in (old | extra).items()}
        pages, grants = bills.pop(key)
        assert len(books) == 24 and len(pages) == 11 and pages.items() <= books.items()
        c, d = grants[0]
        g = 2 - c - d
        histogram[g] += 1
        chart, address = J["layout"](level, flip)
        assert all(k == v for k, v in address.items())
        payers(chart, books, refs, (rev, flip))
        matched = times(chart, books, g)
        local = {v: books[v] for v in M["HIGH"]}
        paired.setdefault((rev, plan), {})[flip] = local, matched
        _, dates, flow, _ = L["compare"](chart, books, 12)
        assert len(flow) == 16
        if g:
            assert {b - a for a, b in pairwise(dates[1:13])} == {1, 2}
        for n, (a, b) in enumerate(flow):
            z = (2*c - 1) * 1j ** (g*n)
            if phase.get((a, b)) != z:
                bad_phase[n] += 1
            if a - b != (z.real - z.imag if g else 0):
                bad_linear[n] += 1
            if n % 2 == 0 and n < 10:
                x, y = grants[n // 2]
                assert z == 2*x - 1 and g == 2 - x - y
    for pair in paired.values():
        (a, first), (b, second) = pair[0], pair[1]
        assert first == second
        assert all(M["LAB"]["reverse_intakes"](a[v]) == b[v] for v in M["HIGH"])
    assert not bills and len(paired) == 24 and len(refs) == 8
    assert histogram == {0: 12, 1: 24, 2: 12}
    print("Arms by saving", dict(histogram))
    print("Absolute phase misses by mark from P5", dict(bad_phase))
    print("Raw A-B misses by mark from P5", dict(bad_linear))
    assert bad_linear == {0: 4, 14: 24, 15: 12}
    assert bad_phase == {14: 12, 15: 24}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    audit()
