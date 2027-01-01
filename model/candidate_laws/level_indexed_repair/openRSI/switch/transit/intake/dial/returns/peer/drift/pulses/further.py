"""Replay further grants, the transferred offset and two repeated buyer experiments."""

from bisect import bisect_right
from graphlib import TopologicalSorter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
MARK = run_path(str(HERE / "delivered.py"))
P, D = MARK["PAYER"], MARK["D"]
FURTHER = "ec0af2863c36852fb438d11e31d874430d88c25d31dbc9475cd549f8c70a77ad"
UNITS = "63f181ac42fb3888221b3dbe856db2bd49f1b05d33424b80960f48fe2f501393"


def marks_at_b(w, marks, b):
    events = [v for inc, v in w[170] if inc]
    assert len(marks) == len(events)
    direct = [m for v, m in zip(events, marks, strict=True) if v == 135]
    assert b == [i for i, e in enumerate(w[135], 1) if e == (0, 170)]
    assert b == [m - 21 + 3 * j - 1 for j, m in enumerate(direct, 1)]


def third(w, sink, a, b):
    # Include every event at 135, even the entries between two dispatches.
    graph = D["N"]["R"]["H"]["graph"](w, sink)
    stops = {}
    for u, v, dates in [
        (131, 170, [129 + 46 * i + 26 * n for i, n in enumerate(a)]),
        (170, 135, [40 * j + 26 * n for j, n in enumerate(b, 1)]),
    ]:
        keys = [(u, i) for i, e in enumerate(w[u]) if e == (1, v)]
        stops.update(zip(keys, dates, strict=True))
    order = list(TopologicalSorter(graph).static_order())
    for delay in (1, 2):
        variable = set()
        j = 0
        for i, e in enumerate(w[135]):
            paid = e == (0, 170)
            j += paid
            stops[135, i] = 26 * (i + 1) + 40 * j + (-delay if paid else 0)
            if not paid:
                variable.add((135, i))
        last = {}
        lower, upper = -(10**9), 10**9
        for event in order:
            values = [
                max((last[p][k] for p in graph[event]), default=-(10**9))
                for k in (0, 1)
            ]
            if event in stops:
                k = int(event in variable)
                assert values[k] < stops[event]
                if k:
                    lower = max(lower, values[0] - stops[event])
                else:
                    upper = min(upper, stops[event] - values[1])
                values[k] = stops[event]
            last[event] = values
        yield lower, upper


def bounds(lo, hi, c):
    return (
        max(40 * j - 46 * i - c * n for i, j, n in lo),
        min(40 * j - 46 * i + c * n for i, j, n in hi),
    )


def paired_predictions(cases, low, high):
    """Three order constraints force a minimum separation between ratios."""
    from fractions import Fraction as F

    # P=19, Q=17, C=8, a=64 is in the closure. Increasing C gives strict room.
    assert max(17 * j - 19 * i - 8 * n for i, j, n in low) == 64
    assert min(17 * j - 19 * i + 8 * n for i, j, n in high) == 64
    assert min(n for _, _, n in high) > 0
    assert (19, 25, 0) in low and {(10, 14, 2), (27, 33, 2)} <= high
    assert F(16, 7 * 19 + 49 * 8) == F(16, 525)
    assert F(8, 19 + 6 * 8) == F(8, 67)
    assert F(6 * 8, 2 * 19 + 18 * 8) == F(24, 91)

    def stops(w, n):
        return [i for i, e in enumerate(w[131], 1) if e == (1, 170)][n - 1 : n + 2]

    for buyer, (w, a, marks) in cases.items():
        assert (a[9], a[16], a[27]) == (
            74,
            123 - (buyer in (50, 71)),
            194 + 2 * (buyer in (31, 50)),
        )

    def pair(left, right, n, credits, raw):
        w, a, m = cases[left]
        z, b, q = cases[right]
        positions = stops(w, n)
        assert positions == stops(z, n)
        assert positions == raw and w[131][: positions[-1]] == z[131][: positions[-1]]
        assert [23 + sum(f for f, v in w[131][:i]) for i in positions] == credits
        return a[n - 1 : n + 2], b[n - 1 : n + 2], m["131"]["131"], q["131"]["131"]

    a, b, m, q = pair(27, 31, 27, [117, 121, 124], [186, 195, 201])
    assert a == [188, 194, 200] and b == [188, 196, 200]
    assert m[:101] == q[:101] and m[:102] == q[:102] and m[102] != q[102]
    w, _, p = cases[27]
    z, _, r = cases[31]
    assert w[170][:174] == z[170][:174]
    assert [i for i, e in enumerate(w[170], 1) if e == (0, 131)][26:29] == [
        162,
        169,
        174,
    ]
    assert p["131"]["170"][:87] == r["131"]["170"][:87]
    assert sum(f for f, v in w[170][:174]) == 87
    assert w[170][167] == (1, 215) and sum(f for f, v in w[170][:168]) == 85
    assert p["135"]["170"][:84] == r["135"]["170"][:84]
    assert [v["135"]["170"][84] for v in (p, r)] == [117, 118]
    assert w[135][:200] == z[135][:200]
    assert tuple(w[135][194:196]) == ((1, 170), (0, 174))
    a, b, m, q = pair(5, 12, 29, [124, 127, 129], [201, 207, 211])
    assert a == [200, 212, 218] and b == [200, 206, 218]
    assert m[:102] == q[:102] and (m[102], q[102]) == (104, 103)
    print("Matched 131 and 170 reports. First distinguishing 135 mark at 170[101].")


def dispatch_only(row, prefix):
    # Number of issues to 170 in the reached prefix at 135.
    a, b = prefix
    assert all(t < u for t, u in zip(b, b[1:]))
    x = [129 + 46 * i + 72 * bisect_right(b, n) for i, n in enumerate(a)]
    y = [112 * j for j in range(1, len(b) + 1)]
    assert all(not j or y[j - 1] < x[i] for i, j in enumerate(row[2]))
    assert all(not j or y[j - 1] > x[i] for i, j in enumerate(row[3]))


def panels():
    raw = decompress((HERE / "payer.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == P["DIGEST"]
    prefixes = json.loads(raw)
    groups = D["archive"]("compared", P["ISSUE"]["EARLIER"])
    groups["within"] = {
        k: D["projection"](w, r, m) for k, w, r, m in D["panels"]("within")
    }
    low, high = set(), set()
    assert prefixes.keys() == groups.keys()
    for group, cases in groups.items():
        assert cases.keys() == prefixes[group].keys()
        for key, row in cases.items():
            lo, hi = P["constraints"](row, prefixes[group][key])
            low.update(lo)
            high.update(hi)
            na, nb = prefixes[group][key]
            assert nb[0] == 4
            dispatch_only(row, (na, nb))
            if group == "0" and key == "C/10":
                assert row[3][37] == 44 and bisect_right(nb, na[37]) == 43
            if group == "4" and key == "A/27-29-46-71":
                assert (10, 14, 2) in hi
            if key == "A/long6-0":
                assert (27, 33, 0) in lo and na[27] == nb[32] == 196
            if key == "A/long6-71":
                assert na[27] == 194 and nb[32] == 196
                assert (27, 33, 2) in hi

    assert "C/10" in prefixes["0"]
    tariff = []
    pairs = {}
    assert all(
        key in groups[group]
        for group, key in (
            ("4", "A/27-29-46-71"),
            ("final", "A/long6-71"),
            ("final", "A/long6-0"),
        )
    )
    spans = []
    total = 0
    assert (27, 33, 2) in high
    for group, digest in [("payer_marks", MARK["DIGEST"]), ("further", FURTHER)]:
        D["DIGESTS"][group] = (digest, 12)
        buyers = set()
        for key, w, r, marks in D["panels"](group):
            u = int(key.split("-")[-1])
            buyers.add(u)
            row = D["projection"](w, r, marks)
            a, b = P["lengths"](w, r)
            lo, hi = P["constraints"](row, (a, b))
            low.update(lo)
            high.update(hi)
            # A common price rule on the signed prefix, with the same upper cap.
            dispatch_only(row, (a, b))
            if group == "payer_marks":
                assert b[0] == 4
            if group == "further":
                assert b[0] == 2 and w[135][:2] == ((0, 100), (0, 170))
                charges = [0]
                for e in w[135]:
                    charges.append(charges[-1] + int(e in ((0, 100), (0, 170))))
                mapped = [[charges[n] for n in side] for side in (a, b)]
                assert all(mapped[1][j] == 2 * (j + 1) for j in range(len(b)))
                tariff.append(bounds(*P["constraints"](row, mapped), 26))
                if u in (27, 31):
                    assert b[31:34] == [188, 194, 200] and [
                        bisect_right(b, n) for n in a[26:29]
                    ] == [32, 33, 34]
                    assert [mapped[0][i] - mapped[0][i - 1] for i in (27, 28)] == [2, 2]
                assert key == f"B/further7-{u}" and r["start"]["135"][0] == 21
                marks_at_b(w, marks["135"]["170"], b)
                total += len(b)
                pairs[u] = w, a, marks
                if u == 71:
                    assert (19, 25, 0) in lo
                assert bounds(lo, hi, 22)[0] == (128 if u in (50, 71) else 126)
                if u in (50, 71):
                    assert (12, 17, 0) in lo
                bounds3 = list(third(w, r["sink"], a, b))
                spans.append(bounds3)
                assert all((hi == 51) == (u in (31, 50)) for _, hi in bounds3)
        assert buyers == set(D["BUYERS"])
    assert 2 * P["required"](low, high) == 25 and bounds(low, high, 26) == (128, 130)
    assert len(tariff) == 12 and (
        max(v[0] for v in tariff),
        min(v[1] for v in tariff),
    ) == (128, 146)
    paired_predictions(pairs, low, high)
    assert total == 457
    for side in zip(*spans, strict=True):
        assert (max(x for x, y in side), min(y for x, y in side)) == (9, 51)
    print(total, "direct marks, price >25, common offset at 26 in (128,130)")


def clearance(d, reverse):
    from dataclasses import replace
    import numpy as np

    lab = d["SET"]["LAB"]
    physical = lab["prepare"](202, seed=1477)
    stock = np.zeros_like(physical.stock)
    stock[list(lab["layers"](physical))] = 1
    mesh, ix = d["SET"]["NATIVE"]["swap"](
        replace(physical, stock=stock, mask=np.zeros_like(physical.mask)), 170, 135
    )
    assert ix[170] == 0 and ix[135] == mesh.bea

    def reserve(base, funds):
        return lab["reserve"](base, {int(ix[u]): n for u, n in funds.items()})

    def pay(bank, u, n=1, limit=-1):
        lab["advance_reserved"](bank, {int(ix[u]): n}, limit=limit, reverse=reverse)
        if limit == -1:
            assert bank.progress[1] == 2

    bank = reserve(
        lab["Settlement"](mesh).advance(),
        {5: 97, 9: 1, 18: 1, 0: 1, 7: 1, 12: 1, 25: 1},
    )
    pay(bank, 5, 97)
    stop = int(bank.credit[ix[18]])
    pay(bank, 9, limit=0)
    while bank.credit[ix[18]] == stop:
        assert bank.progress[1] < 2
        bank.advance(limit=1, reverse=reverse)
    assert (stop, bank.credit[ix[18]]) == (47, 48)
    pay(bank, 18)
    pay(bank, 0)
    assert d["SET"]["SOURCE"]["B"] == "4,1,1,0,0"
    bank = reserve(bank, {5: 4})
    lab["advance_reserved"](
        bank, {int(ix[u]): n for u, n in [(5, 4), (12, 1), (25, 1)]}, reverse=reverse
    )
    pay(bank, 7)
    assert bank.settled and not bank.remaining
    row = d["SET"]["NATIVE"]["SOURCE"]["4,1,1,0,0"]
    for h, values in row["start"].items():
        u = ix[int(h)]
        assert [bank.credit[u], bank.debit[u], bank.stock[u], bank.hand[u]] == values
    start = bank.credit + bank.debit
    assert bank.credit[ix[18]] == 57
    for buyer in (44, 50):
        new = reserve(bank, {buyer: 256})
        ends = []
        for _ in range(256):
            pay(new, buyer)
            ends.append(
                [
                    int(new.credit[ix[u]] + new.debit[ix[u]] - start[ix[u]])
                    for u in (131, 170)
                ]
            )
        assert new.settled and not new.remaining
        w = {}
        for u in range(mesh.sink):
            v = ix[u]
            if new.credit[v] + new.debit[v] == start[v]:
                continue

            def decode(op):
                if op < 3:
                    return 0, int(physical.near[u, op])
                return 1, int(physical.priority[u, op - 3])

            w[u] = [decode(int(op) & 7) for op in new.words(v)[start[v] :]]
        yield buyer, w, new.front[0, bank.credit[0] : new.credit[0]].tolist(), ends


def acquire():
    d = run_path(str(HERE.parents[3] / "radar/dispatch_acquire.py"))
    for row in d["SET"]["NATIVE"]["SOURCE"].values():
        assert row["collar"]["grants"].setdefault("135", 0) == 0
    plan = {
        f"further7-{t}": (
            (46, 14, 1),
            *((None, u, 7) for u in d["BUYERS"]),
            (None, t, 1),
            (None, 135, 2),
        )
        for t in d["BUYERS"]
    }
    rows = {}
    d["take"](rows, "B", d["SET"]["SOURCE"]["B"], plan, None, ((170, 131), (170, 135)))
    assert MARK["digest"](rows) == FURTHER
    left = list(clearance(d, False))
    assert left == list(clearance(d, True))
    payload = json.dumps(left, sort_keys=True, separators=(",", ":")).encode()
    assert sha256(payload).hexdigest() == UNITS


def streams():
    raw = decompress((HERE / "units.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == UNITS
    runs = json.loads(raw)
    assert [row[0] for row in runs] == [44, 50]
    for buyer, words, marks, ends in runs:
        w = {int(u): list(map(tuple, s)) for u, s in words.items()}
        r = {"sink": 6452}
        row = D["projection"](w, r)
        a, b = P["lengths"](w, r)
        marks_at_b(w, marks, b)
        assert b == [6 * j - 2 for j in range(1, len(b) + 1)]
        assert len(ends) == 256 and ends[-1] == [len(w[131]), len(w[170])]
        assert all(x <= y and p <= q for (x, p), (y, q) in zip(ends, ends[1:]))
        ia = [i for i, e in enumerate(w[131]) if e == (1, 170)]
        ib = [i for i, e in enumerate(w[170]) if e == (1, 135)]
        lower, upper = [], []
        for flag, side in enumerate((lower, upper)):
            for i, j in enumerate(row[2 + flag]):
                if j:
                    n = b[j - 1] - a[i]
                    grant = next(
                        k
                        for k, (sa, sb) in enumerate(ends, 1)
                        if sa > ia[i] and sb > ib[j - 1]
                    )
                    side.append((40 * j - 46 * i + 26 * n, grant, i + 1, j, n))
        first = min(
            [z[1:] for z in lower if z[0] >= 129]
            + [z[1:] for z in upper if z[0] <= 129]
        )
        pair = min(
            (max(x[1], y[1]), x, y) for x in lower for y in upper if x[0] >= y[0]
        )
        cap = 2 * P["required"](*P["constraints"](row, (a, b)))
        if buyer == 44:
            assert (len(a), len(b), cap) == (63, 60, 211)
            assert first == (82, 16, 16, 6)
            assert pair == (102, (-26, 64, 12, 12, 0), (-28, 102, 21, 21, 2))
        else:
            assert (len(a), len(b), cap) == (59, 77, 138)
            assert first == (34, 6, 9, 0)
            assert pair == (79, (196, 79, 15, 21, 0), (188, 30, 5, 8, 2))
        print(
            buyer,
            "first offset miss",
            first[0],
            "no offset by",
            pair[0],
            "price >",
            cap,
        )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--acquire"]):
        raise SystemExit(
            "Enable assertions. Add --acquire to regenerate both traversals."
        )
    if sys.argv[1:]:
        acquire()
    streams()
    panels()
