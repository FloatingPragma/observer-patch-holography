"""Transfer pilot comparisons to a new placement. See SUPPLIER_TRANSFER.md."""

from collections import defaultdict
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE / "supplier_dates.py"))
SEARCH = run_path(str(HERE / "order_search.py"))
F = G["F"]
S, T, L, R, U = F["A"]["FIXED"]
AC, BC = F["AC"], F["BC"]
C, B = L, BC
links = SEARCH["links"]
span = G["span"]
C9 = {3440, 3633, 3635, 3822, 3826, 4025, 4224, 4437, 4642}
C13 = C9 | {5088, 4027, 2917, 5550}
# Last postings of selected pairs, one-based.
extra = {(2917, 6): (3086, 3090), (4869, 8): (4650, 5092), (4652, 5): (4439, 4871)}


def forecast(rev, arm):
    # All contacts and the two active marks, before opening the target archive.
    slots = {
        u: sorted((v for v in a if v in links), reverse=rev) for u, a in links.items()
    }
    marks = {u: 128 * (S in b) + 16 * (T in b) for u, b in SEARCH["base"].items()}
    assert {u for u, m in marks.items() if m} == {S, T}
    hand = SEARCH["hand0"].copy()
    w = defaultdict(bytearray)
    matched = {}
    for payments in SEARCH["simulate"]((L, arm), 30):
        incoming = defaultdict(list)
        for u, v in payments:
            if v in links:
                incoming[v].append((u, len(w[u])))
            # More than one port can pay the sink.
            assert links[u][hand[u]] == v
            w[u].append(hand[u] + marks[u])
            hand[u] = (hand[u] + 1) % 3
        for u, arrivals in incoming.items():
            for h, k in sorted(arrivals, reverse=rev):
                matched[u, len(w[u])] = h, k
                w[u].append(3 + slots[u].index(h) + marks[h])
                marks[u] |= marks[h]
    F["trace"](w, matched, slots, links, True, arm)
    return w, matched


def operations(w, m, u):
    return [m[u, i][0] if (u, i) in m else -links[u][v % 8] for i, v in enumerate(w[u])]


def calibration():
    old = {}
    F["M"]["archive"](old)
    for rev in (False, True):
        w, m = old[rev, B]
        for (u, k), payers in extra.items():
            assert operations(w, m, u)[k - 2 : k] == sorted(payers, reverse=rev)
        assert operations(w, m, U) == [
            4439,
            4439,
            -4871,
            *sorted((4439, 4871), reverse=rev),
            -4441,
            -4439,
        ]

    def rows(arm):
        _, eq, _ = G["dates"](*old[False, arm], arm, indexed=True)
        return {(u, i + 1): r for (u, i), r in eq}

    cr = rows(C)
    br = rows(B)
    return old, cr, {key: br[key] for key in extra}


def advance(w, m, arm, rev, old=False):
    # Physical intake earlier than the posting, in half-turn units.
    at, _, _ = G["dates"](w, m, arm, indexed=old)
    early = 4871 if rev else 4439
    arr = [
        at(U, i)[0] - Fraction(1, 2) * int(m.get((U, i), (None,))[0] == early)
        for i in range(len(w[U]))
    ]
    assert arr == sorted(arr)
    if old:
        if arm == B:
            assert arr[4] - arr[3] == Fraction(1, 2)
        return
    i, j = [F["M"]["first"](w, U, bit) for bit in (128, 16)]
    assert sorted([i, j]) == [3, 5]
    assert operations(w, m, U)[4] == -4441
    assert (arr[i] - arr[j]) / 2 == (-1 if arm == AC else 1) + (
        Fraction(1, 4) if rev else -Fraction(1, 4)
    )


def check():
    old, cr, extra_rows = calibration()
    for rev in (False, True):
        for arm in (C, B):
            advance(*old[rev, arm], arm, rev, True)
    small = span(r for (u, i), r in cr.items() if u in C9)
    group = [r for (u, i), r in cr.items() if u in C13]
    broad = span(group + list(extra_rows.values()))
    dropped = [
        span(group + [r for j, r in extra_rows.items() if j != omit]) for omit in extra
    ]
    predictions = {}
    tests = []
    full = []
    for rev, arm in product((False, True), (AC, BC)):
        w, m = forecast(rev, arm)
        predictions[rev, arm] = w, m
        a, r, t, _ = G["probe"](w, m, arm)
        assert all(not small(a[k]) for k in (L, R, "4646"))
        assert not broad(a[U])
        tests.append(a[U])
        full.extend(row for _, row in r + t)
        advance(w, m, arm, rev)
    assert all(any(f(y) for y in tests) for f in dropped)
    prior = span(full)
    joint = span(full + [extra_rows[U, 5]])
    assert all(prior(y) and not joint(y) for y in tests)
    print(
        "Nine calibration stations fix both primary gaps. Three more pairs fix the third with thirteen stations on C."
    )
    # Only here open 533557. Compare every directed match and relevant bit.
    for key, (w, m, _) in F["check"]().items():
        p, q = predictions[key]
        assert q == m
        assert {
            u: bytes(v & (7 + 128 + 16) for v in word) for u, word in w.items()
        } == p
    print(
        "Predicted all contacts and two marks. A quarter-turn handling shift preserves the local order."
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()
