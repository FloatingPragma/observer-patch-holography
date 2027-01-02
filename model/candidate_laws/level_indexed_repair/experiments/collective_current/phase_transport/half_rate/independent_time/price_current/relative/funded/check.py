"""Match direct releases to the paid preparations, then check all intervening jobs."""

from collections import Counter
from hashlib import sha256
from itertools import product
from json import dumps
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "acquire.py"))
Q = run_path(str(HERE.parent / "check.py"))
B = Q["B"]
P = Q["P"]
U, C, X, H, V, Y, D = Q["RING"]
DIGEST = "e3a267162757cb5e95d6b705b1814a96c1641b9c942cc0b8095246a608ecc678"
PAID = "e558a59e0975db2796c6967faeb39553ed676330d3a6a8834ff92adb7c301fec"


def turns(chart, pre, amounts, sales):
    buyers = X, C, D, V
    state = Q["release"](buyers, amounts, pre)
    left = {w: s[0] for w, s in zip(buyers, state, strict=True)}
    door = {w: s[1] for w, s in zip(buyers, state, strict=True)}
    out = Counter()
    initial = door.copy()
    xd = left[X] + left[D]
    assert left[C] == 0
    assert V not in {w for u in (X, C, D) for w in chart[u][0]}
    assert set(chart[V][0]).isdisjoint(buyers)
    for j, (bids, hexes) in enumerate(sales):
        pages = {int(k): bytes.fromhex(word) for k, word in hexes.items()}
        pos = Counter()
        for a, bid in zip(B["ORDER"], bids, strict=True):
            assert bid == (left[a] == 0)
            left[a] += bid - 1
            d = door[a]
            b = chart[a][0][d]
            assert pages[a][pos[a]] == d and pages[b][pos[b]] == 3 + chart[b][1].index(
                a
            )
            pos[a] += 1
            pos[b] += 1
            door[a] = (d + 1) % 3
            if b in buyers:
                left[b] += 1
            else:
                out[a, b] += 1
        assert dict(pos) == {w: len(z) for w, z in pages.items()}
        assert door == initial
        assert (left[X], left[C], left[V]) == (1, 1, 0)
        assert left[D] == (state[2][0] == 3 and j == 0)
    assert len(out) == 8 and set(out.values()) == {2}
    subtotal = sum(sum(bids[:9]) for bids, _ in sales)
    assert subtotal == 12 - xd
    return sum(sales[0][0]), sum(sales[1][0]), subtotal


def main():
    keys, rows = B["load"](R["FILE"], DIGEST)
    assert len(keys) == 166 and keys == sorted(keys)
    assert [tuple(r[:5]) for r in rows] == [
        (r, f, i, a, b)
        for r, f, i in product((False, True), (False, True), R["CASES"])
        for a, b in R["ARMS"]
    ]
    controls = B["load"](HERE.parents[1] / "resting_pair/second.json.gz", PAID)
    paid = {
        (r, f, i, *arm[0]): arm
        for r, f, i, ids, arms in controls
        for arm in arms
        if ids == keys
    }
    assert len(paid) == len(rows)
    starts = B["load"](R["LAB"] / "aliases.json.gz", B["OPENINGS"])
    recorded = {}
    response = Counter()
    for rev, flip, i, a, b, stops, digest in rows:
        ref = paid[rev, flip, i, a, b]
        free = ref[3]
        assert sha256(dumps(free, separators=(",", ":")).encode()).hexdigest() == digest
        setup = dict(zip(keys, ref[1], strict=True))
        amounts = starts[i][0]
        chart = P["layout"](202, flip)[0]
        results = []
        for k, (lengths, tests, first, again) in zip((5, 6), stops, strict=True):
            pre = {
                w: bytes.fromhex(z)[:n]
                for w, z, n in zip(keys, free, lengths, strict=True)
            }
            assert [len(pre[w]) for w in keys] == lengths
            assert pre[U].count(3 + chart[U][1].index(Q["R"]["PAYER"])) == k
            m, r, t = turns(chart, pre, amounts, [first, again])
            route = []
            for name, (jobs, hexes) in zip(Q["R"]["PLANS"], tests, strict=True):
                assert all(
                    not setup[w] for ticket in jobs if ticket for w in ticket[:2]
                )
                assert all(int(w) in keys for w in hexes)
                appended = [hexes.get(str(w), "") for w in keys]
                dest = Q["check_probe"](
                    chart, keys, pre, amounts, name, [jobs, appended]
                )
                route.append(dest[-1])
            assert route[-1] is None
            report = route[2]
            if report is not None:
                assert (m, report) in ((5, C), (6, Y))
            response[i, report] += 1
            results.append((m, r, t, report, tuple(int(z is not None) for z in route)))
        assert recorded.setdefault((i, a, b), results) == results
        active = i != 3
        assert [v[3] is not None for v in results] == [active and a != b] * 2
        assert [z[1] for z in results] == [8 - a * b] * 2
        if active:
            assert [z[2] for z in results] == (
                [9, 10] if a + b == 0 else [8, 8] if a + b == 1 else [7, 7]
            )
            assert [z[0] for z in results] == (
                [6, 6]
                if a + b == 0
                else ([5, 6] if i in (54, 71, 84) else [6, 5]) if a + b == 1 else [4, 4]
            )
        else:
            assert [z[2] for z in results] == (
                [10, 10] if a + b == 0 else [9, 9] if a + b == 1 else [7, 7]
            )
            assert [z[0] for z in results] == ([5, 4] if a * b else [6, 6])
    for i in R["CASES"]:
        assert recorded[i, 1, 0] == recorded[i, 0, 1]
        print(i, [(a, b, recorded[i, a, b]) for a, b in R["ARMS"]])
    print("D destinations", response)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
