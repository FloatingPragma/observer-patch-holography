"""Read two-ended tickets, five local prices and all 85 calibrated first doors."""

from collections import Counter
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
OLD = HERE.parents[1] / "recurring_charge"
common = runpy.run_path(str(OLD / "read.py"))
read_books, assay, meter, signed = (
    common[key] for key in ("read_books", "assay", "meter", "signed")
)
U, S, T, P, N = 32676887, 32676884, 32676880, 32676882, 32674317
SITES = (U, S, T, P, N)


def profile(panel, roster, q, offsets, stock):
    sides = assay(panel["doors"], roster, offsets)
    starts = {}
    prices = panel["work"]
    assert set(map(int, prices)) == set(SITES)
    for home in SITES:
        work = prices[str(home)]
        local, paid = read_books(work["words"], roster)
        word = local[home]
        assert len(word) == 1 + work["free"] == sum(paid.values())
        assert all(role == "out" for role, _, _ in word)
        doors = roster[str(home)][0]
        start = doors.index(word[0][1])
        starts[home] = start
        assert offsets[home][start] == sides[home]
        assert all(v == doors[(start + i) % 3] for i, (_, v, _) in enumerate(word))
        n = 2 + work["free"] - work["cost"]
        assert n == stock[home] and work["cost"] == (2 if n == 0 else 1)
    inventory = {z: signed(sides[z] + q.get(z, 0) * stock[z]) for z in offsets}
    return inventory, stock.copy(), starts


def apply(row, roster, stock, expected):
    payer, status, words = row
    assert payer == expected
    local, paid = read_books(words, roster)
    if status == 8:
        assert not words and stock[payer] < 2
        return None
    ((u, v, tag),) = paid
    assert status == 0 and stock[payer] >= 2 and paid[u, v, tag] == 1 and u == payer
    assert local == {u: [("out", v, tag)], v: [("in", u, tag)]}
    stock[u] -= 1
    stock[v] += 1
    return v, tag


def score(row, mode, change, roster, q, offsets):
    stock = Counter([S, T, P] + row["grants"])
    assert len(row["grants"]) == 4 and set(stock) <= set(SITES)
    if mode in ("live", "noassist"):
        assert [stock[z] for z in SITES] == [
            2,
            1 + (change == 1),
            2 - (change == -1),
            1,
            1 - change,
        ]
    else:
        start = 1 + change if mode == "local" else 1
        assert [stock[z] for z in SITES] == [start, 2, 2, 1, 2 - start]
    seen = {"open": profile(row["opening"], roster, q, offsets, stock)}
    events = iter(row["relay"])
    ubook = []
    for donor in (S, T):
        result = apply(next(events), roster, stock, donor)
        if result is None:
            if mode == "noassist":
                assert next(events, None) is None and set(row) == {
                    "grants",
                    "opening",
                    "relay",
                }
                return seen
            tag = int(donor == T)
            assert apply(next(events), roster, stock, U) == (donor, tag)
            ubook.append(("out", donor, tag))
            result = apply(next(events), roster, stock, donor)
        assert result == (U, 1)
        ubook.append(("in", donor, 1))
    assert next(events, None) is None
    assert [ev for ev in ubook if ev[0] == "in"] == [("in", S, 1), ("in", T, 1)]
    assert ubook[-1] == ("in", T, 1)
    helps = [v for kind, v, _ in ubook if kind == "out"]
    assert helps == ([S, T][: 1 - change] if mode in ("live", "noassist") else [])
    seen["cut"] = profile(row["cut"], roster, q, offsets, stock)
    assert stock[S] == stock[T] == stock[P] == 1
    assert stock[U] == (3 if mode == "turn" else 3 + change)
    first = (S, T, P)[1 - change]
    assert roster[str(U)][0][seen["cut"][2][U]] == first
    counts = []
    for on, shot in enumerate(row["shots"]):
        cp = stock.copy()
        assert shot["grant"] == (P if on else N)
        cp[shot["grant"]] += 1
        if on:
            assert apply(shot["probe"], roster, cp, P) == (U, 2)
        else:
            assert shot["probe"] is None
        local, paid = read_books(shot["work"], roster)
        assert shot["status"] == 8 and shot["paid"] == sum(paid.values()) == cp[U] - 1
        door = roster[str(U)][0]
        start = door.index(first)
        series = [door[(start + i) % 3] for i in range(shot["paid"])]
        tag = 3 if on else 1
        assert local[U] == [("out", v, tag) for v in series]
        assert paid == Counter((U, v, tag) for v in series)
        for v in set(series):
            assert local[v] == [("in", U, tag)] * series.count(v)
        cp[U] -= len(series)
        cp.update(series)
        seen["probe" if on else "park"] = profile(shot["final"], roster, q, offsets, cp)
        counts.append(Counter(series))
    assert len(counts) == 2
    if mode != "turn":
        assert (counts[1] - counts[0]) == {S: 1} and not (counts[0] - counts[1])
    return seen


def difference(left, right, cyclic):
    delta = {z: left.get(z, 0) - right.get(z, 0) for z in left.keys() | right.keys()}
    if cyclic:
        delta = {z: signed(n) for z, n in delta.items()}
    return {z: n for z, n in delta.items() if n}


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    old = json.loads(gzip.decompress((OLD / "books.json.gz").read_bytes()))
    assert len(data) == 24
    for pr in (0, 1):
        (roster,) = [
            p["roster"] for p in old["panels"] if p["priority"] == pr and not p["gap"]
        ]
        q, offsets = meter(roster, old["support"], old["reporters"])
        assert len(q) == 36 and len(offsets) == 85
        assert [q.get(u, 0) for u in SITES] == [0, 1, 1, 1, 0]
        assert roster[str(U)][0] == [P, S, T]

        def arm(mode, x):
            return data[f"{pr}/{mode}/{x}"]

        modes = ("live", "turn", "local", "noassist")
        results = {
            (m, x): score(arm(m, x), m, x, roster, q, offsets)
            for m in modes
            for x in (-1, 0, 1)
        }
        for x in (-1, 1):
            donor = S if x == 1 else T
            for cut in ("open", "cut", "probe", "park"):
                at = U if cut == "cut" else donor
                a, b = (results["live", v][cut] for v in (x, 0))
                assert difference(a[0], b[0], True) == {at: x}
                assert difference(a[1], b[1], False) == {at: x, N: -x}
                if cut == "cut":
                    assert [z for z in SITES if a[2][z] != b[2][z]] == [U]
        for x in (-1, 0, 1):
            live = arm("live", x)
            local = arm("local", x)
            assert live["cut"] == local["cut"] and live["shots"] == local["shots"]
            fixed = results["turn", x]["cut"]
            assert fixed[1][U] == 3 and fixed[2][U] == results["live", x]["cut"][2][U]
            assert results["live", x]["cut"][0][U] == fixed[0][U]
            assert ("cut" in results["noassist", x]) == (x == 1)
    print(
        "Both signs move from different donors to the same initially unchanged target at its second receipt."
    )
    print(
        "Opposite local work contrasts move with them. The probe arrival is common at credit 3."
    )
    print(
        "After target payout, both work and ternary contrasts return to their original donors in probe and parked controls."
    )
    print(
        "Hand-only substitutes match the first exit. Matching local stock as well reproduces the entire fresh response."
    )


if __name__ == "__main__":
    main()
